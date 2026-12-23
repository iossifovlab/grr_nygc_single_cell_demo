// Stream exact BED fragments into genomic bins, then sort each bin by start.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace {
constexpr unsigned bin_bits = 22;
constexpr unsigned pass_bits = 11;
constexpr unsigned pass_buckets = 1 << pass_bits;
constexpr unsigned pass_mask = pass_buckets - 1;

struct Fragment {
    uint32_t start;
    uint32_t end;
    uint32_t cell;
    uint32_t count;
};

struct Spill {
    std::filesystem::path path;
    std::ofstream output;
    uint64_t records = 0;
};

struct Chromosome {
    std::map<uint32_t, Spill> bins;
};

struct Barcode {
    std::string field_with_tab;
    uint64_t fragment_rows = 0;
};

uint32_t number(std::string_view text) {
    uint32_t result = 0;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() ||
        text.empty() || (text.size() > 1 && text.front() == '0')) {
        throw std::runtime_error("Noncanonical BED integer field");
    }
    return result;
}

void append_number(std::string& output, uint32_t value) {
    char number_chars[16];
    auto converted = std::to_chars(number_chars, number_chars + sizeof(number_chars), value);
    output.append(number_chars, converted.ptr);
}

void sort_by_start(std::vector<Fragment>& rows, std::vector<Fragment>& buffer) {
    for (unsigned shift : {0u, pass_bits}) {
        std::array<size_t, pass_buckets> counts{};
        for (const auto& row : rows) {
            ++counts[(row.start >> shift) & pass_mask];
        }
        size_t next = 0;
        for (auto& count : counts) {
            const size_t bin_size = count;
            count = next;
            next += bin_size;
        }
        for (const auto& row : rows) {
            buffer[counts[(row.start >> shift) & pass_mask]++] = row;
        }
        rows.swap(buffer);
    }
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: sort_fragments SCRATCH BARCODE_COUNTS ROW_COUNTS\n";
        return 2;
    }
    try {
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);

        const std::filesystem::path scratch = argv[1];
        std::map<std::string, Chromosome> chromosomes;
        std::unordered_map<std::string, uint32_t> by_barcode;
        std::vector<Barcode> barcodes;
        std::string last_chrom, last_barcode;
        Chromosome* current_chrom = nullptr;
        uint32_t cell = 0;
        uint64_t lines = 0, support = 0, file_number = 0;
        std::string line;
        while (std::getline(std::cin, line)) {
            std::array<std::string_view, 5> fields;
            size_t offset = 0;
            for (unsigned k = 0; k < fields.size() - 1; ++k) {
                const auto tab = line.find('\t', offset);
                if (tab == std::string::npos || tab == offset) {
                    throw std::runtime_error("Malformed five-column BED record");
                }
                fields[k] = std::string_view(line).substr(offset, tab - offset);
                offset = tab + 1;
            }
            fields.back() = std::string_view(line).substr(offset);
            const uint32_t start = number(fields[1]);
            const uint32_t end = number(fields[2]);
            const uint32_t count = number(fields[4]);
            if (start >= end || count == 0) {
                throw std::runtime_error("Invalid fragment coordinates or count");
            }
            if (last_chrom != fields[0]) {
                last_chrom.assign(fields[0]);
                current_chrom = &chromosomes[last_chrom];
            }
            if (last_barcode != fields[3]) {
                last_barcode.assign(fields[3]);
                const auto [location, inserted] = by_barcode.try_emplace(last_barcode, barcodes.size());
                cell = location->second;
                if (inserted) {
                    barcodes.push_back({last_barcode + "\t", 0});
                }
            }

            auto& spill = current_chrom->bins[start >> bin_bits];
            if (spill.records == 0) {
                spill.path = scratch / ("bin." + std::to_string(file_number++));
                spill.output.exceptions(std::ios::failbit | std::ios::badbit);
                spill.output.open(spill.path, std::ios::binary);
            }
            const Fragment fragment{start, end, cell, count};
            spill.output.write(reinterpret_cast<const char*>(&fragment), sizeof(fragment));
            ++spill.records;
            ++barcodes[cell].fragment_rows;
            ++lines;
            support += count;
        }
        if (std::cin.bad() || lines == 0) {
            throw std::runtime_error("Could not read fragments to completion");
        }
        for (auto& [unused, chrom] : chromosomes) {
            for (auto& [bin, spill] : chrom.bins) {
                spill.output.close();
            }
        }

        std::ofstream barcode_table(argv[2]);
        barcode_table.exceptions(std::ios::failbit | std::ios::badbit);
        for (const auto& barcode : barcodes) {
            barcode_table << barcode.field_with_tab << barcode.fragment_rows << '\n';
        }
        barcode_table.close();
        std::ofstream row_table(argv[3]);
        row_table.exceptions(std::ios::failbit | std::ios::badbit);
        row_table << lines << '\t' << support << '\n';
        row_table.close();

        std::vector<Fragment> rows, buffer;
        std::string output;
        output.reserve(5 * 1024 * 1024);
        uint64_t emitted = 0;
        for (const auto& [name, chrom] : chromosomes) {
            const std::string chrom_field = name + "\t";
            for (const auto& [bin, spill] : chrom.bins) {
                rows.resize(spill.records);
                buffer.resize(spill.records);
                std::ifstream input(spill.path, std::ios::binary);
                input.exceptions(std::ios::failbit | std::ios::badbit);
                input.read(reinterpret_cast<char*>(rows.data()), rows.size() * sizeof(Fragment));
                input.close();
                std::filesystem::remove(spill.path);
                sort_by_start(rows, buffer);
                for (const auto& row : rows) {
                    output.append(chrom_field);
                    append_number(output, row.start);
                    output.push_back('\t');
                    append_number(output, row.end);
                    output.push_back('\t');
                    output.append(barcodes[row.cell].field_with_tab);
                    append_number(output, row.count);
                    output.push_back('\n');
                    ++emitted;
                    if (output.size() >= 4 * 1024 * 1024) {
                        std::cout.write(output.data(), output.size());
                        output.clear();
                    }
                }
            }
        }
        std::cout.write(output.data(), output.size());
        std::cout.flush();
        if (!std::cout || emitted != lines) {
            throw std::runtime_error("Sorted output file had a different record count or a write error");
        }
    } catch (const std::exception& error) {
        std::cerr << "Fragment sorting failed: " << error.what() << '\n';
        return 1;
    }
}
