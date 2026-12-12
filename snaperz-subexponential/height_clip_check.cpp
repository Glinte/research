// Finite certificate for all positive prefix lengths at ceiling k >= 2.
// Compile as C++17 with optimization. See height-clip.md for the reductions.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

using Cell = std::uint8_t;
using Row = std::vector<Cell>;

// Slots 0 and size()-1 are the two exterior heights, 0 and k.
static void advance_row(const Row &x, Row &y, int k, int start = 1) {
    const int m = int(x.size()) - 2;
    if (k == 18 && std::find(x.begin() + start, x.end() - 1, k) != x.end() - 1)
        throw std::logic_error("unbounded case used a ceiling");
    for (int j = 1; j <= m; ++j) {
        Cell a = x[j - 1], b = x[j], c = x[j + 1];
        // When a=b+1 the two choices agree before subtracting one.
        Cell up = b + 1;
        Cell mask = -((b == k) | (b == Cell(c + 1)));
        Cell raw = (a & mask) | (up & ~mask);
        y[j] = raw - (a == up);
    }
}

static bool zero(const Row &x) {
    return std::all_of(x.begin() + 1, x.end() - 1, [](Cell a) { return !a; });
}

// Find a violation already with a zero suffix height. For an incomplete
// left end, test only cells whose entire dependence fits inside x.
static int violation(Row x, int k, bool complete) {
    const int m = int(x.size()) - 2;
    Row y = x;
    const int limit = complete ? 51000 : m - 1;
    for (int s = 1; s <= limit; ++s) {
        advance_row(x, y, k, complete ? 1 : s);
        const int hi = std::min(k - 1, complete ? m : m - s);
        for (int d = 1; d <= hi; ++d) {
            int j = m + 1 - d;
            if (x[j - 1] < d && x[j] >= d && y[j] > x[j])
                return s;
        }
        x.swap(y);
    }
    return 0;
}

// Every successful pair is checked for *all* suffix heights from the start.
static int certify(int m, int k) {
    Row x(m + 2, 0);
    x.back() = static_cast<Cell>(k);
    Row y = x;
    for (int t = 1; t <= 1000; ++t) {
        advance_row(x, y, k);
        for (int j = 1; j <= m; ++j) {
            if (x[j - 1] < x[j] && x[j] >= m + 1 - j && y[j] > x[j])
                throw std::logic_error("missed a counterexample");
        }
        if (zero(y)) return t;
        x.swap(y);
    }
    throw std::logic_error("unresolved pair");
}

static int verify(int k) {
    const int r = k == 5 ? 7020 : k == 6 || k == 7 ? 2048 : 512;
    Row x{0, static_cast<Cell>(k)};
    std::map<Row, int> first;
    int maximum = 0, clocks = 0;
    for (int m = 1;; ++m) {
        // U_m = free(U_(m-1)) || 0. Retain the final r entries.
        Row y = x;
        advance_row(x, y, k);
        if (m > r) y.erase(y.begin() + 1);
        y.insert(y.end() - 1, 0);
        x.swap(y);
        if (m < std::min(k, 17)) continue;
        if (m >= r) {
            auto result = first.emplace(x, m);
            if (!result.second) {
                int start = result.first->second;
                if ((m - start) % 16)
                    throw std::logic_error("check the residue classes separately");
                std::cout << "k=" << k << " window=" << r << " start=" << start
                          << " period=" << m - start << " max=" << maximum << '\n';
                return clocks;
            }
        }
        int s = violation(x, k, m < r);
        if (k >= 17) {
            constexpr int times[] = {444, 2, 4, 4, 10, 2, 4, 4,
                                     24, 2, 4, 4, 10, 2, 4, 4};
            if (s != times[m % 16])
                throw std::logic_error("wrong obstruction time");
        }
        if (s) {
            maximum = std::max(maximum, s);
        } else {
            if (m >= r) throw std::logic_error("incomplete dependence window");
            int p = certify(m, k);
            std::cout << "clock " << k << ' ' << m << ' ' << p << '\n';
            ++clocks;
        }
    }
}

int main() {
    int clocks = 0;
    for (int k = 2; k <= 18; ++k) clocks += verify(k);
    std::cout << "verified " << clocks << " clocks\n";
}
