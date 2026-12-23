#include <htslib/bgzf.h>
#include <htslib/tbx.h>

#include <algorithm>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <queue>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace {
using Barcodes = std::unordered_map<uint32_t, std::string>;
using Libraries = std::map<std::string, Barcodes>;

uint32_t number(std::string_view text) {
    uint32_t value = 0;
    const auto end = text.data() + text.size();
    const auto result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw std::runtime_error("Invalid integer: " + std::string(text));
    }
    return value;
}

uint32_t encode_barcode(std::string_view barcode) {
    if (barcode.size() != 18 || barcode.substr(16) != "-1") {
        throw std::runtime_error("Unexpected native barcode: " + std::string(barcode));
    }
    uint32_t encoded = 0;
    for (char base : barcode.substr(0, 16)) {
        // The two central bits are distinct for all four ASCII bases.
        encoded = (encoded << 2) | ((base >> 1) & 3);
    }
    return encoded;
}

Libraries read_atlas(const char* filename) {
    std::ifstream input(filename);
    std::string line;
    if (!std::getline(input, line) || line != "library_id\tatac_barcode\tCellID") {
        throw std::runtime_error("Invalid atlas barcode map");
    }
    Libraries libraries;
    while (std::getline(input, line)) {
        std::string_view row(line);
        const auto a = row.find('\t');
        const auto b = row.find('\t', a + 1);
        if (a == row.npos || b == row.npos || b + 1 >= row.size()) {
            throw std::runtime_error("Incomplete atlas row");
        }
        auto& barcodes = libraries[std::string(row.substr(0, a))];
        auto [record, inserted] = barcodes.emplace(
            encode_barcode(row.substr(a + 1, b - a - 1)), row.substr(b + 1)
        );
        if (!inserted) {
            throw std::runtime_error("Duplicate library/barcode mapping: " + line);
        }
    }
    return libraries;
}

class LibraryStream {
public:
    LibraryStream(const std::string& library, const Barcodes& barcodes, const std::string& source,
                  const char* chromosome, uint32_t first, uint32_t last)
        : barcodes_(barcodes), filename_(source + "/" + library + "/fragments.tsv.gz"),
          index_(tbx_index_load(filename_.c_str()), tbx_destroy),
          file_(hts_open(filename_.c_str(), "r"), hts_close),
          query_(nullptr, hts_itr_destroy), first_(first), last_(last) {
        if (!index_ || !file_) {
            throw std::runtime_error("Cannot open " + filename_ + " and its Tabix index");
        }
        int tid = tbx_name2id(index_.get(), chromosome);
        if (tid >= 0) {
            query_.reset(tbx_itr_queryi(index_.get(), tid, first, last));
            if (!query_) {
                throw std::runtime_error("Cannot query interval in " + filename_);
            }
        }
    }

    ~LibraryStream() { free(line_.s); }

    bool next() {
        if (!query_) {
            return false;
        }
        int result;
        while ((result = tbx_itr_next(file_.get(), index_.get(), query_.get(), &line_)) >= 0) {
            start = query_->curr_beg;
            // Tabix reports overlaps. Assign a row to the one window containing its start.
            if (start < first_ || start >= last_) {
                continue;
            }
            std::string_view row(line_.s, line_.l);
            const auto fourth = row.rfind('\t');
            const auto third = row.rfind('\t', fourth - 1);
            const auto native = row.substr(third + 1, fourth - third - 1);
            auto match = barcodes_.find(encode_barcode(native));
            if (match != barcodes_.end()) {
                prefix = row.substr(0, third + 1);
                suffix = row.substr(fourth);
                cell = &match->second;
                return true;
            }
        }
        if (result < -1) {
            throw std::runtime_error("Tabix read failed in " + filename_);
        }
        return false;
    }

    uint32_t start = 0;
    std::string_view prefix;
    std::string_view suffix;
    const std::string* cell = nullptr;

private:
    const Barcodes& barcodes_;
    const std::string filename_;
    std::unique_ptr<tbx_t, decltype(&tbx_destroy)> index_;
    std::unique_ptr<htsFile, decltype(&hts_close)> file_;
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> query_;
    kstring_t line_{0, 0, nullptr};
    uint32_t first_;
    uint32_t last_;
};

void write_block(BGZF* output, std::string& buffer) {
    if (bgzf_write(output, buffer.data(), buffer.size()) != static_cast<ssize_t>(buffer.size())) {
        throw std::runtime_error("Could not write BGZF output");
    }
    buffer.clear();
}

void merge_window(const char* map, const char* source, const char* chromosome,
                  uint32_t first, uint32_t last, const char* filename) {
    const auto atlas = read_atlas(map);
    std::vector<std::unique_ptr<LibraryStream>> streams;
    using Head = std::pair<uint32_t, size_t>;
    std::priority_queue<Head, std::vector<Head>, std::greater<Head>> queue;
    for (const auto& [name, barcodes] : atlas) {
        auto stream = std::make_unique<LibraryStream>(name, barcodes, source, chromosome, first, last);
        if (stream->next()) {
            queue.emplace(stream->start, streams.size());
            streams.push_back(std::move(stream));
        }
    }

    std::unique_ptr<BGZF, decltype(&bgzf_close)> output(bgzf_open(filename, "w1"), bgzf_close);
    if (!output) {
        throw std::runtime_error("Could not create BGZF output");
    }
    std::string buffer;
    buffer.reserve(1024 * 1024 + 128);
    uint64_t rows = 0;
    uint64_t support_sum = 0;
    uint32_t support_max = 0;
    while (!queue.empty()) {
        const auto [start, index] = queue.top();
        queue.pop();
        auto& stream = *streams[index];
        buffer.append(stream.prefix);
        buffer.append(*stream.cell);
        buffer.append(stream.suffix);
        buffer.push_back('\n');
        const auto support = number(stream.suffix.substr(1));
        support_sum += support;
        support_max = std::max(support_max, support);
        ++rows;
        if (buffer.size() >= 1024 * 1024) {
            write_block(output.get(), buffer);
        }
        if (stream.next()) {
            if (stream.start < start) {
                throw std::runtime_error("Native fragments are not sorted by start");
            }
            queue.emplace(stream.start, index);
        }
    }
    write_block(output.get(), buffer);
    if (bgzf_close(output.release()) != 0) {
        throw std::runtime_error("Could not close BGZF output");
    }
    std::cout << rows << '\t' << support_sum << '\t' << support_max << '\n';
}
}

int main(int argc, char** argv) {
    hts_set_log_level(HTS_LOG_ERROR);
    try {
        if (argc == 5 && std::string_view(argv[1]) == "index") {
            return tbx_index_build3(argv[2], argv[3], 0, number(argv[4]), &tbx_conf_bed) == 0 ? 0 : 1;
        }
        if (argc != 7) {
            throw std::runtime_error("Expected barcode map, source directory, contig, start, end, and output");
        }
        merge_window(argv[1], argv[2], argv[3], number(argv[4]), number(argv[5]), argv[6]);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
