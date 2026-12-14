// Enumerate complete erasure records, counting each prefix once.
// g++ -O3 -std=c++17 erasure_census.cpp -o /tmp/erasure_census
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <string_view>

namespace {
using Word = std::uint64_t;
struct Counts {
    Word total = 0, gap = 0, time = 0;
    std::array<Word, 7> early{};
};
constexpr int fast_limit = 31;
#if defined(__SIZEOF_INT128__)
constexpr int limit = 36;
#else
constexpr int limit = fast_limit;
#endif
Counts counts[limit+1];

// Rotate the bits following old zeros in 0W, then drop the final zero.
// See mass_kernel_tape.inverse_bits. Reserve the top two bits.
template<class Tape>
inline Tape inverse(Tape x) {
    Tape starts = (x << 1) & ~x;
    Tape u = (x ^ (x + (starts << 1))) >> 1;
    Tape old = x >> 1;
    return ((x & old) | (u & ~old)) >> 1;
}

template<bool paired, class Tape>
void visit(Tape x, Word time, int n, int last) {
    // At depth n-1 try all first deletion times of an n-unit parent.
    Tape y = paired ? (x << 4) + 12 : (x << 2) + 2;
    Word gap = 0;
    do {
        y = inverse(y);
        if (paired) y = inverse(y);
        ++gap;
        if (n < last) visit<paired>(y, time + gap, n+1, last);
        // Include the preceding delimiter to distinguish 20 from 30, 40, ...
    } while (paired ? (y & 31) != 12 : (y & 2) == 0);

    Counts& c = counts[n];
    c.total += gap;
    c.gap = std::max(c.gap, gap);
    c.time = std::max(c.time, time + gap);
    for (unsigned j = 0; j < c.early.size(); ++j) {
        Word bound = Word(n) << j;
        if (bound > time) c.early[j] += std::min(gap, bound - time);
    }
}

template<bool paired>
void enumerate(int n) {
#if defined(__SIZEOF_INT128__)
    if (n * (1 + paired) > fast_limit)
        return visit<paired, __uint128_t>(0, 0, 1, n);
#endif
    visit<paired, Word>(0, 0, 1, n);
}
} // namespace

int main(int argc, char** argv) {
    bool paired = argc == 3 && std::string_view(argv[2]) == "--paired";
    std::string_view arg = argc > 1 ? argv[1] : "";
    int n = 0;
    auto parsed = std::from_chars(arg.begin(), arg.end(), n);
    if ((argc != 2 && !paired) || parsed.ec != std::errc{} ||
        parsed.ptr != arg.end() || n < 1 || n > limit / (1 + paired)) {
        std::cerr << "usage: erasure_census UNITS [--paired]\n"
                  << "Use 1.." << limit << " ordinary units or 1.."
                  << limit / 2 << " paired units.\n";
        return 2;
    }
    if (paired) enumerate<true>(n);
    else enumerate<false>(n);

    std::cout << "units,total,max_gap,max_time";
    for (unsigned j = 0; j < counts[1].early.size(); ++j)
        std::cout << ",by_" << (1 << j) << "n";
    std::cout << '\n';
    for (int i = 1; i <= n; ++i) {
        const Counts& c = counts[i];
        std::cout << i << ',' << c.total << ',' << c.gap << ',' << c.time;
        for (auto v : c.early) std::cout << ',' << v;
        std::cout << '\n';
    }
}
