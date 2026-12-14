// Lower bounds for every binary tree on the time bits. See time-tensor.md.
// Supply width, number of low time bits, 'positive' or 'empty', and sites.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Bits = __uint128_t;

static int lowest(Bits x) {
    return uint64_t(x) ? __builtin_ctzll(uint64_t(x)) : 64 + __builtin_ctzll(uint64_t(x >> 64));
}

// Scan assignments in increasing order of the represented integer.
static std::vector<int> assignments(int mask, int limit) {
    std::vector<int> out;
    int x = 0;
    do {
        out.push_back(x);
        x = (x - mask) & mask;
    } while (x && int(out.size()) < limit);
    return out;
}

static int affine_rank(const std::vector<uint8_t>& tape, const std::vector<int>& rows, int columns) {
    Bits basis[128] = {};
    auto read = [&](int b) {
        Bits value = 0;
        for (int j = 0; j < int(rows.size()); ++j)
            value |= Bits(tape[rows[j] | b]) << j;
        return value;
    };
    // These differences give the same witness for the complementary tape.
    const Bits origin = read(0);
    int rank = 0;
    for (int b = (-columns) & columns; b; b = (b - columns) & columns) {
        Bits x = read(b) ^ origin;
        while (x) {
            int j = lowest(x);
            if (!basis[j]) {
                basis[j] = x;
                if (++rank == int(rows.size())) return rank;
                break;
            }
            x ^= basis[j];
        }
    }
    return rank;
}

int main(int argc, char** argv) {
    if (argc < 5) throw std::invalid_argument("give n m positive|empty site [site ...]");
    int n = std::stoi(argv[1]), m = std::stoi(argv[2]);
    if (n < 2 || m < 2 || m > 21) throw std::invalid_argument("need n >= 2 and 2 <= m <= 21");
    std::vector<int> sites;
    std::string mode = argv[3];
    if (mode != "positive" && mode != "empty") throw std::invalid_argument("unknown mode");
    for (int j = 4; j < argc; ++j) {
        int i = std::stoi(argv[j]);
        if (i <= 0 || i >= n) throw std::invalid_argument("need non-head sites in range");
        sites.push_back(i);
    }
    int length = 1 << m;
    std::vector<std::vector<uint8_t>> tapes(sites.size(), std::vector<uint8_t>(length));
    std::vector<int> x(n+2), y(n+2);
    x[1] = n;
    int used = length;
    for (int t = 0; t < length; ++t) {
        for (int k = 0; k < int(sites.size()); ++k)
            tapes[k][t] = (x[sites[k]+1] > 0) == (mode == "positive");
        if (t && x[1] == n) {
            used = t+1;
            break;
        }
        for (int i = 1; i <= n; ++i)
            y[i] = x[i] ? (!x[i-1]) + x[i]*(x[i+1] > 0) : std::max(0, x[i-1]-1);
        x.swap(y);
    }

    int small = (m+2)/3, block = 1 << (2*small-2);
    int goal = std::min(1 << small, (used+block-1)/block);
    std::vector<int> wins(sites.size());
    int checked = 0, missed = 0, lower = goal;
    for (int a = 1; a < length-1; ++a) {
        int count = __builtin_popcount(a);
        int b = length-1-a;
        if (count < small || 2*count > m || (2*count == m && a > b)) continue;
        auto rows = assignments(a, goal);
        int best = 0;
        for (int k = 0; k < int(sites.size()); ++k) {
            best = std::max(best, affine_rank(tapes[k], rows, b));
            if (best == goal) {
                ++wins[k];
                break;
            }
        }
        ++checked;
        if (best < goal) ++missed;
        lower = std::min(lower, best);
    }
    std::cout << n << ' ' << m << ' ' << mode << ' ' << used << ' ' << checked
              << ' ' << lower << ' ' << missed;
    for (int win : wins) std::cout << ' ' << win;
    std::cout << '\n';
}
