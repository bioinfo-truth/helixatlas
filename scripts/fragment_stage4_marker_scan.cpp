// Reference-free assay selection. Input TSV is generated from eligible PE150 pairs.
// Output one row per physical mate observation of a candidate biallelic marker.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>

using Word = std::uint64_t;
constexpr int flank = 12;
constexpr int width = 2 * flank + 1;
constexpr Word flank_mask = (Word(1) << (2 * flank)) - 1;
constexpr Word word_mask = (Word(1) << (2 * width)) - 1;

Word flanks(Word word) {
    return ((word >> (2 * flank + 2)) << (2 * flank)) | (word & flank_mask);
}

struct Support {
    // Different positions in the oriented read supply an inexpensive offset screen.
    // The Python caller and final inference keep raw identities and paired starts.
    std::array<short, 4> first_offset{};
    std::array<bool, 4> two_offsets{};
    void observe(unsigned allele, short offset) {
        if (first_offset[allele] == 0) first_offset[allele] = offset;
        if (first_offset[allele] != offset) two_offsets[allele] = true;
    }
};

template<class Visit>
void scan(const std::string& path, unsigned limit, Visit visit) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open PE150 table");
    std::string line, id, first, second, q1, q2;
    for (unsigned row = 0; row < limit && std::getline(input, line); ++row) {
        std::istringstream fields(line);
        if (!(fields >> id >> first >> second >> q1 >> q2)) throw std::runtime_error("Invalid PE150 row");
        for (int mate = 0; mate < 2; ++mate) {
            const auto& seq = mate ? second : first;
            const auto& qual = mate ? q2 : q1;
            if (seq.size() != 150 || qual.size() != 150) throw std::runtime_error("Expected PE150");
            Word forward = 0, reverse = 0;
            for (int i = 0; i < 150; ++i) {
                const auto code = std::string("ACGT").find(seq[i]);
                if (code == std::string::npos) throw std::runtime_error("Non-ACGT base");
                forward = ((forward << 2) | code) & word_mask;
                reverse = (reverse >> 2) | ((3 - code) << (2 * width - 2));
                if (i + 1 < width || qual[i-flank] < '5') continue;
                const Word f = flanks(forward), r = flanks(reverse);
                if (f == r) continue;
                bool reversed = r < f;
                unsigned allele = ((reversed ? reverse : forward) >> (2 * flank)) & 3;
                int center = i - flank;
                visit(id, mate, center, std::min(f, r), allele, reversed);
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::unordered_map<Word, Support> markers;
    scan(argv[1], 32000, [&](const auto&, int, int, Word key, unsigned, bool) { markers.try_emplace(key); });
    scan(argv[1], ~0u, [&](const auto&, int, int at, Word key, unsigned allele, bool rev) {
        auto iter = markers.find(key);
        if (iter != markers.end()) iter->second.observe(allele, 1 + (rev ? 149-at : at));
    });
    for (auto it = markers.begin(); it != markers.end();) {
        if (std::count(it->second.two_offsets.begin(), it->second.two_offsets.end(),true) != 2)
            it = markers.erase(it);
        else ++it;
    }
    scan(argv[1], ~0u, [&](const auto& id, int mate, int at, Word key, unsigned allele, bool rev) {
        if (markers.count(key)) std::cout << id << '\t' << key << '\t' << allele << '\t'
                                         << mate << '\t' << at << '\t' << rev << '\n';
    });
    std::cerr << "biallelic marker flanks " << markers.size() << '\n';
}
