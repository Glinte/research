// Largest gap visible in G^t O_n at a rank strictly below n.
// Build with g++ -std=c++17 -O3 peak_gap.cpp -o /tmp/peak_gap
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <string_view>
#include <vector>

namespace {
constexpr unsigned K = 10;
constexpr unsigned mask = ((1u << K) - 1) << 2;
using Block = std::uint16_t;

// Two pending control bits at the low end followed by K fresh bits.
// A Fredkin gate emits its control and leaves two bits for the next gate.
auto table() {
    std::array<Block, 1 << (K + 2)> result{};
    for (unsigned w = 0; w < result.size(); ++w) {
        unsigned word = w;
        for (unsigned j = 0; j < K; ++j) {
            unsigned x = (word >> j) & 7;
            if (x == 3 || x == 5) word ^= 6u << j;
        }
        result[w] = ((word << 2) & mask) | (word >> K);
    }
    return result;
}

bool parse(std::string_view s, int &n) {
    auto answer = std::from_chars(s.data(), s.data() + s.size(), n);
    return answer.ec == std::errc{} && answer.ptr == s.data() + s.size()
           && n >= 0;
}
}  // namespace

int main(int argc, char **argv) {
    int n, horizon;
    if (argc != 3 || !parse(argv[1], n) || !n || n > 10000000
        || !parse(argv[2], horizon)) return 2;

    // The erasing right boundary is an infinite tail of ones. Allow
    // at least two tail bits so all emitted blocks end past W(O_n).
    int blocks = (2 * n + 2 + K - 1) / K;
    std::vector<Block> fresh(blocks, mask);
    unsigned control = 1;
    for (int j = 3; j < 2 * n; j += 2)
        fresh[(j - 2) / K] ^= 1u << (2 + (j - 2) % K);

    int best = 0, when = 0, rank = 0, site = 0;
    auto scan = [&](int t) {
        int ones = 0, zeros = 0, start = 0;
        for (int j = 0; j < 2 * n; ++j) {
            unsigned bit = j < 2 ? (control >> j) & 1
                : (fresh[(j-2) / K] >> (2 + (j-2) % K)) & 1;
            if (bit) {
                if (++ones == n) return;
                start = zeros;
            } else if (++zeros - start > best) {
                best = zeros - start;
                when = t;
                rank = ones;
                site = start;
            }
        }
    };

    const auto lut = table();
    scan(0);
    for (std::int64_t t = 1; t <= horizon; ++t) {
        unsigned prev = lut[fresh[0] | control];
        control = (prev >> 2) & 3;
        bool zero_block = prev < 4;
        unsigned common = prev;
        for (int j = 1; j < blocks; ++j) {
            unsigned cur = lut[fresh[j] | (prev & 3)];
            fresh[j-1] = ((prev >> 2) | ((cur & mask) << (K-2))) & mask;
            zero_block |= cur < 4;
            common &= cur;
            prev = cur;
        }
        if ((common & mask) == mask) break;
        fresh.back() = ((prev >> 2) | (3u << K)) & mask;
        // Any run of at least 2K-1 zeros contains an aligned zero block.
        if (best < int(2 * K - 2) || zero_block) scan(t);
    }
    std::printf("%d %d %d %d %d\n", n, best, when, rank, site);
}
