// Independent SWAR verification of the extremal divider states.
// Supply results/divider-order.txt on standard input.
#include <cstdint>
#include <iostream>
#include <string>

using u64 = std::uint64_t;

static bool check(const std::string &word) {
    const unsigned n = word.size();
    if (n < 8 || n > 63) return false;
    u64 lo = 0, hi = 0;
    for (unsigned j = 0; j < n; ++j) {
        if (word[j] < '0' || word[j] > '3') return false;
        const u64 v = word[j] - '0';
        lo |= (v & 1) << j;
        hi |= (v >> 1) << j;
    }
    const u64 first_lo = lo, first_hi = hi;
    const u64 last = u64(1) << (n - 1);
    // Bits at or above n have no influence on the first n digits.
    for (u64 t = 0; t < last/2; ++t) {
        const u64 mask = 1 | ((lo & hi) << 1);
        hi ^= mask & ~lo;
        lo ^= mask;
    }
    return !((hi ^ first_hi) & (last - 1)) && ((lo ^ first_lo) & (2*last - 1)) == last;
}

int main() {
    std::string word;
    for (int n = 8; n <= 32; ++n) {
        if (!(std::cin >> word) || int(word.size()) != n || !check(word)) {
            std::cerr << "invalid witness at " << n << "\n";
            return 1;
        }
    }
    if (std::cin >> word) return 1;
    std::cout << "verified 8 through 32\n";
}
