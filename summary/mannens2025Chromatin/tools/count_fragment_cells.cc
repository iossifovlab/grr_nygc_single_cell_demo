#include <htslib/bgzf.h>

#include <array>
#include <cstdint>
#include <cstring>
#include <deque>
#include <future>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>

namespace {
constexpr size_t workers = 8;
constexpr size_t chunk_size = 12 * 1024 * 1024;

struct Counts {
    std::deque<std::string> barcodes;
    std::unordered_map<std::string_view, uint64_t> rows;
};

const char* delimiter(const char* begin, const char* end, char value) {
    const auto result = static_cast<const char*>(std::memchr(begin, value, end - begin));
    if (!result) {
        throw std::runtime_error("Invalid fragment row");
    }
    return result;
}

void count_chunk(const std::string& buffer, Counts& counts) {
    const char* row = buffer.data();
    const char* end = row + buffer.size();
    while (row < end) {
        const auto last = delimiter(row, end, '\n');
        if (*row != '#') {
            const auto first = delimiter(row, last, '\t');
            const auto second = delimiter(first + 1, last, '\t');
            const auto third = delimiter(second + 1, last, '\t');
            const auto fourth = delimiter(third + 1, last, '\t');
            const std::string_view cell(third + 1, fourth - third - 1);
            auto found = counts.rows.find(cell);
            if (found == counts.rows.end()) {
                counts.barcodes.emplace_back(cell);
                counts.rows.emplace(counts.barcodes.back(), 1);
            } else {
                ++found->second;
            }
        }
        row = last + 1;
    }
}

void count_file(const char* path) {
    BGZF* file = bgzf_open(path, "r");
    if (!file || bgzf_check_EOF(file) != 1 || bgzf_mt(file, 8, 128) < 0) {
        throw std::runtime_error("Cannot open a complete BGZF fragment table");
    }
    std::array<Counts, workers> counts;
    std::array<std::string, workers> buffers;
    std::array<std::future<void>, workers> jobs;
    std::string carry;
    for (size_t number = 0; ; ++number) {
        size_t slot = number % workers;
        if (jobs[slot].valid()) {
            jobs[slot].get();
        }
        auto& buffer = buffers[slot];
        buffer = carry;
        size_t prefix = buffer.size();
        buffer.resize(prefix + chunk_size);
        const ssize_t received = bgzf_read(file, buffer.data() + prefix, chunk_size);
        if (received < 0) {
            throw std::runtime_error("BGZF decoding or CRC check failed");
        }
        if (received == 0) {
            if (!carry.empty()) {
                throw std::runtime_error("Missing final newline");
            }
            break;
        }
        buffer.resize(prefix + received);
        const auto last = buffer.find_last_of('\n');
        if (last == std::string::npos) {
            throw std::runtime_error("No complete record in decoded chunk");
        }
        carry = buffer.substr(last + 1);
        buffer.resize(last + 1);
        jobs[slot] = std::async(std::launch::async, [&, slot] {
            count_chunk(buffers[slot], counts[slot]);
        });
    }
    for (auto& job : jobs) {
        if (job.valid()) {
            job.get();
        }
    }
    if (bgzf_close(file) != 0) {
        throw std::runtime_error("BGZF close failed");
    }

    std::map<std::string, uint64_t> combined;
    for (const auto& result : counts) {
        for (const auto& [cell, rows] : result.rows) {
            combined[std::string(cell)] += rows;
        }
    }
    std::cout << "CellID\tfragment_rows\n";
    for (const auto& [cell, rows] : combined) {
        std::cout << cell << '\t' << rows << '\n';
    }
}
}

int main(int argc, char** argv) {
    try {
        if (argc != 2) {
            throw std::runtime_error("Expected the published BGZF filename");
        }
        count_file(argv[1]);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
