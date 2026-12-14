// Measure the repetition criterion of support-repeat.md on literal packed laps.
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "repeat_scale.h"

namespace {
using snaperz::repetition::Result;
using snaperz::repetition::Blocks;
using snaperz::repetition::cubes;
using snaperz::repetition::repeat_scale;
using std::vector;
using Column = vector<uint8_t>;

struct Rule {
    bool possible = true;
    std::map<std::pair<int, int>, int> table;

    void observe(int phase, int input, int output) {
        if (possible)
            possible = table.emplace(std::make_pair(phase, input), output).first->second == output;
    }
};

// Trim one copy from each end. Count pieces with a consistent rule
// at every phase, admitting either direction of travel.
Result decoders(const vector<int>& clock, const vector<int>& b,
                const vector<int>& multiple, const vector<int>& u) {
    const int limit = clock.size()/3;
    vector<int> prime(limit+1);
    for (int i = 2; i <= limit; ++i)
        if (!prime[i])
            for (int j = i; j <= limit; j += i) prime[j] = i;
    Result worst;
    cubes(clock, [&](const Blocks& word, int start, int end, int d) {
        // A nonprimitive block is a prime number of identical pieces.
        for (int h = d; h > 1;) {
            int p = prime[h];
            if (word.right(start, d/p) >= start+d) return;
            while (h % p == 0) h /= p;
        }
        int pieces = 0, t = start+d;
        while (t < end-d) {
            ++pieces;
            std::array<Rule, 4> rule;
            for (; t < end-d; ++t) {
                int phase = t%d, m = multiple[t], w = u[t+1];
                rule[0].observe(phase, b[t], m);
                rule[1].observe(phase, 4*m+2*u[t]+w, b[t]);
                rule[2].observe(phase, 2*b[t]+w, 2*m+u[t]);
                rule[3].observe(phase, 2*b[t]+u[t], 2*m+w);
                if (std::none_of(rule.begin(), rule.end(),
                                 [](const Rule& r) { return r.possible; }))
                    break;
            }
        }
        if (pieces > worst.scale) worst = {pieces, start+1, end, d};
    });
    return worst;
}

Result scan(const Column& left, const Column& center, const Column& right, int pieces) {
    std::map<std::pair<int, int>, int> symbols;
    vector<int> clock, overlap, multiple, u;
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
        u.push_back(right[start]);
    }
    if (!pieces) return decoders(clock, overlap, multiple, u);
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
    if (argc < 3) throw std::invalid_argument("usage: support_repeat PIECES|--decode WIDTH...");
    int pieces = 0;
    if (std::string(argv[1]) != "--decode") {
        pieces = std::stoi(argv[1]);
        if (pieces < 1) throw std::invalid_argument("expected a positive piece count");
    }
    for (int i = 2; i < argc; ++i) packed(std::stoi(argv[i]), pieces);
}
