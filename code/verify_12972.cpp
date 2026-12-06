// Read a single graph6 record from standard input and its block list from argv[1].
// Example: gzip -dc srg12972_1190_199_100.g6.gz | ./verify qr47_dodecads.blocks
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
constexpr int n = 12972;
constexpr int words = (n + 63) / 64;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

int main(int argc, char** argv) {
    require(argc == 2, "expected a block list");
    std::ifstream input(argv[1]);
    require(input.good(), "cannot read block list");
    std::vector<Word> blocks;
    // Base-47 index of a sorted quadruple, independent of the code construction.
    std::vector<int> four(47*47*47*47);
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        std::array<int,12> p;
        Word block = 0;
        for (int j = 0; j < 12; ++j) {
            require(bool(fields >> p[j]) && p[j] >= 0 && p[j] < 47, "bad point");
            require(j == 0 || p[j-1] < p[j], "points must increase");
            block |= Word(1) << p[j];
        }
        std::string extra;
        require(!(fields >> extra), "extra point");
        blocks.push_back(block);
        for (int a=0; a<12; ++a) for (int b=0; b<a; ++b)
            for (int c=0; c<b; ++c) for (int d=0; d<c; ++d)
                ++four[((p[a]*47+p[b])*47+p[c])*47+p[d]];
    }
    require(blocks.size() == n, "block count");
    int covered = 0;
    for (int count : four) {
        if (count) { require(count == 36, "4-design failure"); ++covered; }
    }
    require(covered == 178365, "missing a four-subset");
    std::cout << "All 178365 four-subsets have multiplicity 36.\n";

    require(bool(std::getline(std::cin, line)), "missing graph6 line");
    require(line.size() == 4 + (std::int64_t(n)*(n-1)/2+5)/6, "graph6 size");
    require(line[0] == '~' && (line[1]-63)*4096+(line[2]-63)*64+line[3]-63 == n, "graph6 order");
    for (std::size_t i=1; i<line.size(); ++i)
        require(line[i] >= 63 && line[i] <= 126, "bad graph6 character");
    require(std::cin.peek() == std::char_traits<char>::eof(), "extra graph data");
    std::vector<std::array<Word,words>> adj(n);
    std::array<std::int64_t,13> hist{};
    std::int64_t pos = 0, edges = 0;
    for (int j=1; j<n; ++j) for (int i=0; i<j; ++i, ++pos) {
        int meet = std::popcount(blocks[i] & blocks[j]);
        require(meet == 0 || meet == 2 || meet == 4 || meet == 6, "invalid intersection");
        ++hist[meet];
        bool edge = (line[4+pos/6]-63) & (1 << (5-pos%6));
        require(edge == (meet == 0 || meet == 6), "edge rule");
        if (edge) {
            ++edges;
            adj[i][j/64] |= Word(1) << (j%64);
            adj[j][i/64] |= Word(1) << (i%64);
        }
    }
    for (const auto& row : adj) {
        int degree = 0;
        for (Word word : row) degree += std::popcount(word);
        require(degree == 1190, "wrong degree");
    }
    for (int j=1; j<n; ++j) for (int i=0; i<j; ++i) {
        int count = 0;
        for (int w=0; w<words; ++w) count += std::popcount(adj[i][w] & adj[j][w]);
        bool edge = (adj[i][j/64] >> (j%64)) & 1;
        require(count == (edge ? 199 : 100), "common-neighbor failure");
    }
    for (int meet : {0,2,4,6})
        std::cout << "Intersection " << meet << ": " << hist[meet] << " unordered pairs.\n";
    std::cout << n << " degrees checked, " << edges << " edges, " << pos
              << " unordered pairs checked. SRG(12972,1190,199,100) OK.\n";
}
