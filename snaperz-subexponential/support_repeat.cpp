// Measure the repetition criterion of support-repeat.md on literal packed laps.
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "repeat_scale.h"

namespace {
using snaperz::repetition::Result;
using snaperz::repetition::repeat_scale;
using std::vector;
using Column = vector<uint8_t>;

Result scan(const Column& left, const Column& center, const Column& right, int pieces) {
    std::map<std::pair<int, int>, int> symbols;
    vector<int> clock, overlap, multiple;
    int p = center.size();
    // The packed seam is a zero. The final positive run can end at p.
    for (int t = 0; t < p;) {
        int zero = t;
        while (t < p && !center[t]) ++t;
        if (t == p) break;
        int start = t, b = 0, r = 0;
        while (t < p && center[t]) {
            b += left[t];
            r += !right[t];
            ++t;
        }
        auto key = std::make_pair(start-zero, t-start);
        clock.push_back(symbols.emplace(key, symbols.size()).first->second);
        overlap.push_back(b);
        multiple.push_back(r > 1);
    }
    return repeat_scale(clock, overlap, multiple, pieces);
}

void packed(int n, int pieces) {
    if (n < 1 || n > 255) throw std::invalid_argument("width outside 1..255");
    vector<Column> columns(n);
    vector<int> x(n);
    x[0] = n;
    do {
        if (columns.front().size() == 3000000)
            throw std::runtime_error("measurement cap exceeded");
        for (int i = 0; i < n; ++i) columns[i].push_back(x[i] > 0);
        for (int i = n-2; i >= 0; --i) {
            if (!x[i]) continue;
            if (x[i+1]) {
                ++x[i];
                --x[i+1];
            } else {
                x[i+1] = x[i]-1;
                x[i] = 1;
            }
        }
    } while (x[0] != n);

    Result worst;
    int site = 0;
    // The head has no births and the terminal site always has b=1.
    for (int i = 1; i+1 < n; ++i) {
        auto r = scan(columns[i-1], columns[i], columns[i+1], pieces);
        if (r.scale > worst.scale) {
            site = i;
            worst = r;
        }
    }
    std::cout << n << ' ' << columns.front().size() << ' ' << site << ' '
              << worst.scale << ' ' << worst.a << ' ' << worst.b << ' '
              << worst.shift << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 3) throw std::invalid_argument("usage: support_repeat PIECES WIDTH...");
    int pieces = std::stoi(argv[1]);
    if (pieces < 1) throw std::invalid_argument("expected a positive piece count");
    for (int i = 2; i < argc; ++i) packed(std::stoi(argv[i]), pieces);
}
