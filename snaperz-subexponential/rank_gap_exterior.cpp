// Verify the 44-rank prefix exclusion on the full width-92 packed lap.
// Build with g++ -O3 -std=c++17 rank_gap_exterior.cpp -o /tmp/exterior
#include <cstdint>
#include <iostream>

int main() {
    using Word = std::uint64_t;
    constexpr int m = 46;
    constexpr Word goal = 0x8340cb78155243ULL;
    constexpr Word mask = (Word(1)<<56)-1;
    constexpr Word root = (Word(1)<<m)-1;
    Word a = root, b = 0, c = 0;
    for (Word t = 0; t < 400000000; ++t) {
        if ((a & mask) == goal) return 1;
        const Word active = 0x5555555555555555ULL << ((m-1+t)%2);
        // All bond tests read the old tape, including across limb seams.
        const Word x = active & ((a<<1) | (a<<2)) & (a ^ (a>>1) ^ (b<<63));
        const Word y = active & ((b<<1) | (b<<2) | (a>>63) | (a>>62))
                              & (b ^ (b>>1) ^ (c<<63));
        const Word z = active & ((c<<1) | (c<<2) | (b>>63) | (b>>62))
                              & (c ^ (c>>1));
        a ^= x ^ (x<<1);
        b ^= y ^ (y<<1) ^ (x>>63);
        c ^= z ^ (z<<1) ^ (y>>63);
        if (c >> (3*m-128)) return 2;
        if (t%2 && a == root && !b && !c) {
            std::cout << t+1 << " packed ticks, no prefix match\n";
            return 0;
        }
    }
    return 3;
}
