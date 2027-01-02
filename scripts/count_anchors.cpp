// Count requested 31-mers on both strands of an uncompressed FASTA.
// Input keys are uppercase ACGT, one per line. Do not cross N or contig breaks.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>

using Word = std::uint64_t;
constexpr Word mask = (Word(1) << 62) - 1;
constexpr Word bucket = (Word(1) << 21) - 1;
static bool wanted[bucket + 1];

int base(char c) {
    switch (c | 32) {
        case 'a': return 0;
        case 'c': return 1;
        case 'g': return 2;
        case 't': return 3;
        default: return -1;
    }
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    std::unordered_map<Word, std::string> keys;
    std::unordered_map<std::string, Word> counts;
    std::string line;
    while (std::cin >> line) {
        if (line.size() != 31) return 2;
        Word f = 0, r = 0;
        for (char c : line) {
            int b = base(c);
            if (b < 0) return 3;
            f = f * 4 + b;
            r = (r >> 2) | (Word(3 - b) << 60);
        }
        keys[f] = line;
        counts[line] = 0;
        wanted[f & bucket] = wanted[r & bucket] = true;
    }
    std::ifstream in(argv[1]);
    if (!in || !std::cin.eof()) return 4;
    int length = 0;
    Word f = 0, r = 0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line.front() == '>') {
            length = 0;
            f = r = 0;
            continue;
        }
        for (char c : line) {
            if (c == '\r') continue;
            int b = base(c);
            if (b < 0) {
                length = 0;
                f = r = 0;
                continue;
            }
            f = (f * 4 + b) & mask;
            r = (r >> 2) | (Word(3 - b) << 60);
            if (length < 31) ++length;
            if (length == 31 && wanted[f & bucket]) {
                for (Word w : {f, r}) {
                    auto it = keys.find(w);
                    if (it != keys.end()) ++counts[it->second];
                }
            }
        }
    }
    if (!in.eof() || in.bad()) return 5;
    for (const auto& item : counts)
        std::cout << item.first << '\t' << item.second << '\n';
    return std::cout.flush() ? 0 : 6;
}
