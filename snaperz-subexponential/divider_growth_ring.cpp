// Enumerate the positive-depth zero basin of a cyclic base-four divider.
// Build with g++ -std=c++17 -O3 divider_growth_ring.cpp -o /tmp/divider_ring

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>

using Bits = std::uint32_t;
using Count = std::uint64_t;

template <unsigned N> struct Basin {
    static_assert(N >= 1 && N <= 16 && (N & (N-1)) == 0);
    static constexpr Bits mask = (Bits{1} << N)-1;

    Count nodes = 0, binary = 0, leaves = 0, longest = 0;
    Bits witness = 0;

    static Bits rotate(Bits x, unsigned stride) {
        return ((x << stride) | (x >> (N-stride))) & mask;
    }

    // Given c_i = l_i + 2 h_i, solve b_{i+1} = [c_i + b_i = 1].
    // Some h_i must be set, so a full lap always forgets its initial bit.
    static Bits unique_bits(Bits l, Bits h) {
        Bits g = l & ~h, p = mask ^ h;
        for (unsigned stride = 1; stride < N; stride *= 2) {
            g ^= p & rotate(g, stride);
            p &= rotate(p, stride);
        }
        return rotate(g, 1);
    }

    void visit(Bits l, Bits h, Count depth) {
        for (;;) {
            ++nodes;
            Bits b;
            if (h) {
                b = unique_bits(l, h);
            } else {
                ++binary;
                if (__builtin_parity(l)) {
                    ++leaves;
                    if (depth > longest) {
                        longest = depth;
                        witness = l;
                    }
                    return;
                }
                // Both the exclusive prefix XOR and its complement solve.
                b = l;
                for (unsigned stride = 1; stride < N; stride *= 2)
                    b ^= b << stride;
                b = (b << 1) & mask;
                visit(l ^ (b ^ mask), l & ~b, depth+1);
            }
            h ^= l & b;
            l ^= b;
            ++depth;
        }
    }

    // Check the longest leaf by literal forward ring iteration.
    Count verify() const {
        unsigned digits[N];
        for (unsigned i = 0; i < N; ++i)
            digits[i] = (witness >> i) & 1;
        for (Count t = 0; t <= longest; ++t) {
            if (std::all_of(digits, digits+N, [](unsigned x) { return x == 0; }))
                return t;
            unsigned prev = digits[N-1];
            for (auto &x : digits) {
                unsigned next = (x + 4 - (prev == 1)) % 4;
                prev = x;
                x = next;
            }
        }
        std::abort();
    }

    void run() {
        visit(mask, 0, 1);
        if (verify() != longest || 2*leaves != binary+1)
            std::abort();
        std::cout << N << ' ' << nodes << ' ' << binary << ' ' << leaves
                  << ' ' << longest << ' ' << witness << '\n';
    }
};

int main(int argc, char **argv) {
    unsigned limit = argc == 2 ? std::atoi(argv[1]) : 16;
    std::cout << "width nodes binary leaves depth witness\n";
    if (limit >= 1) Basin<1>().run();
    if (limit >= 2) Basin<2>().run();
    if (limit >= 4) Basin<4>().run();
    if (limit >= 8) Basin<8>().run();
    if (limit >= 16) Basin<16>().run();
}
