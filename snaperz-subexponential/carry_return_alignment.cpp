// Check the primitive terminal period at every packed width 3 through 52.
// g++ -O3 -std=c++17 carry_return_alignment.cpp -o /tmp/align
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

static bool check(int n) {
    std::vector<unsigned> x(n);
    x[0] = n;
    constexpr int cap = 128;
    std::uint64_t count[cap+1][cap+1]{}, period = 0;
    // At the root, precisely the preceding n-2 terminal bits are zero.
    int ones = 0, zeros = n-2;
    do {
        if (x.back()) {
            ones = std::min(cap, ones+1);
        } else if (ones) {
            ++count[zeros][ones];
            ones = 0;
            zeros = 1;
        } else {
            zeros = std::min(cap, zeros+1);
        }
        for (int j=1; j<n; ++j) {
            if (x[j-1]>1) {
                --x[j-1];
                ++x[j];
            } else if (x[j-1]) {
                x[j-1] += x[j];
                x[j] = 0;
            }
        }
        if (++period>100000000) return false;
    } while (x[0] != unsigned(n));
    if (ones || zeros != n-2) return false;

    std::uint64_t divisor = period;
    for (const auto& row : count)
        for (auto k : row) divisor = std::gcd(divisor, k);
    std::cout << n << ' ' << period << ' ' << divisor << '\n';
    return divisor == 1;
}

int main() {
    for (int n=3; n<=52; ++n)
        if (!check(n)) return 1;
}
