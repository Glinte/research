// Least scale at which either operand is constant on each aligned component.
// Literal packed laps and arbitrary words. See rank-product-alignment-census.md.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "repeat_scale.h"

namespace {
using std::vector;
using snaperz::repetition::Result;

// One representative, and a second one if either coordinate varies.
struct Range {
    int first = -1;
    int other = -1;

    bool add(int i, const vector<int>& a, const vector<int>& b, Result& clash) {
        if (i < 0) return true;
        if (first < 0) first = i;
        for (int j : {first, other}) {
            if (j >= 0 && a[i] != a[j] && b[i] != b[j]) {
                clash.a = j;
                clash.b = i;
                return false;
            }
        }
        if (a[i] != a[first] || b[i] != b[first]) other = i;
        return true;
    }
};

int find(vector<int>& parents, int i) {
    while (parents[i] != i) {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    return i;
}

struct Edge {
    int i, j, next;
};

Result measure(const vector<int>& word, const vector<int>& a, const vector<int>& b) {
    const int n = int(word.size());
    if (n < 4) return {};
    // Every nontrivial component shares at least the central symbol.
    vector<Range> seen(*std::max_element(word.begin(), word.end())+1);
    vector<bool> active(seen.size());
    bool any = false;
    Result result;
    for (int i = 1; i < n-1; ++i) {
        const int c = word[i];
        if (!active[c] && !seen[c].add(i, a, b, result))
            any = active[c] = true;
    }
    if (!any) return {};
    vector<int> next(n+1), head(n, -1);
    vector<Edge> edges;
    int bound = 0;
    snaperz::repetition::cubes(word, [&](const auto&, int start, int end, int d) {
        // Keep only the first eligible shift per endpoint and dyadic band.
        if (d >= bound) {
            bound = 1;
            while (bound <= d) bound *= 2;
            next[n] = n;
            for (int i = n; i-- > 0;)
                next[i] = active[word[i]] ? i : next[i+1];
        }
        for (int i = find(next, start+d); i < end-2*d; i = next[i]) {
            int scale = std::min(i-start, end-d-1-i)/d;
            edges.push_back({i, i+d, head[scale]});
            head[scale] = int(edges.size())-1;
            next[i] = find(next, i+1);
        }
    });
    vector<int> parent(n), size(n, 1);
    vector<Range> ranges(n);
    std::iota(parent.begin(), parent.end(), 0);
    for (int i = 0; i < n; ++i) ranges[i].first = i;
    for (int scale = n; --scale > 0;) {
        for (int t = head[scale]; t >= 0; t = edges[t].next) {
            const Edge& edge = edges[t];
            int x = find(parent, edge.i);
            int y = find(parent, edge.j);
            if (x == y) continue;
            if (size[x] < size[y]) std::swap(x,y);
            for (int i : {ranges[y].first, ranges[y].other}) {
                if (!ranges[x].add(i, a, b, result)) {
                    result.scale = scale+1;
                    result.shift = edge.j-edge.i;
                    return result;
                }
            }
            size[x] += size[y];
            parent[y] = x;
        }
    }
    return {};
}

using Column = vector<uint8_t>;

enum class Mode { support, gaps, amounts, reflected_gaps, reflected_amounts };

Result site(const Column& left, const Column& center, const Column& right,
            int modulus, Mode mode, int& first, int& second, int64_t& count) {
    std::map<std::array<int,5>, int> ids;
    vector<int> word, a, b, births;
    int previous = 0, last_long = -1, hidden = 0;
    const bool reflected = mode == Mode::reflected_gaps || mode == Mode::reflected_amounts;
    const bool gaps = mode == Mode::gaps || mode == Mode::reflected_gaps;
    // On the reflected duration list the clock is artificial and can
    // temporarily differ from tick time. The episode order stays fixed.
    int clock = 0;
    for (int t = 0; t < int(center.size());) {
        if (!center[t]) {
            ++t;
            continue;
        }
        int start = t, hits = 0, discharges = 0;
        while (t < int(center.size()) && center[t]) {
            hits += left[t] > 0;
            discharges += right[t] == 0;
            ++t;
        }
        int initial = right[start] > 0;
        if (!initial && center[start] == 1) {
            hidden = 1;
            continue;
        }
        int m = t-start;
        int transfer = center[t-1] > 1;
        int z = start-previous;
        int mirror = m-hits+center[start];
        int duration = reflected ? mirror : m;
        int tag = mode == Mode::support ? 2*initial+transfer : int((reflected ? m : mirror) > 1);
        clock += z;
        int Z = duration == 1 ? -2 : last_long < 0 ? -1 : clock-last_long;
        clock += duration;
        previous = t;
        if (duration > 1) last_long = clock;
        std::array<int,5> key{duration,z,tag,Z,int(word.size())%modulus};
        word.push_back(ids.emplace(key, int(ids.size())).first->second);
        a.push_back(gaps ? hidden : m-hits);
        b.push_back(gaps ? initial : !(initial && transfer) || discharges > 1);
        hidden = 0;
        births.push_back(start);
    }
    count += int(word.size());
    Result r = measure(word, a, b);
    if (r.scale > 1) {
        first = births[r.a];
        second = births[r.b];
    }
    return r;
}

void packed(int n, int modulus, Mode mode) {
    if (n < 1 || n > 255) throw std::invalid_argument("width outside 1..255");
    vector<Column> columns(n+1);
    vector<int> x(n);
    x[0] = n;
    do {
        if (columns[0].size() == 24000000)
            throw std::runtime_error("measurement cap exceeded");
        for (int j = 0; j < n; ++j) columns[j].push_back(x[j]);
        for (int j = n-1; j-- > 0;) {
            if (!x[j]) continue;
            if (!x[j+1]) {
                x[j+1] = x[j]-1;
                x[j] = 1;
            } else {
                ++x[j];
                --x[j+1];
            }
        }
    } while (x[0] != n);
    columns[n].resize(columns[0].size());
    Result worst;
    int64_t count = 0;
    int best = 0, time_a = 0, time_b = 0;
    for (int j = 1; j < n; ++j) {
        int first = 0, second = 0;
        Result r = site(columns[j-1], columns[j], columns[j+1], modulus, mode, first, second, count);
        if (r.scale > worst.scale) {
            worst = r;
            best = j;
            time_a = first;
            time_b = second;
        }
    }
    std::cout << n << ' ' << columns[0].size() << ' ' << count << ' ' << best << ' '
              << worst.scale << ' ' << worst.a << ' ' << worst.b << ' ' << worst.shift
              << ' ' << time_a << ' ' << time_b << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--words") {
        std::string s, a, b;
        while (std::cin >> s >> a >> b) {
            if (s.size() != a.size() || s.size() != b.size())
                throw std::invalid_argument("expected three equal lengths");
            auto letters = [](const std::string& text) {
                vector<int> out;
                for (unsigned char c : text) out.push_back(c);
                return out;
            };
            Result r = measure(letters(s), letters(a), letters(b));
            std::cout << r.scale << ' ' << r.a << ' ' << r.b << ' ' << r.shift << '\n';
        }
    } else {
        int i = 1, modulus = 1;
        Mode mode = Mode::support;
        if (argc > i) {
            std::string arg = argv[i];
            if (arg == "--gaps") mode = Mode::gaps;
            if (arg == "--amounts") mode = Mode::amounts;
            if (arg == "--reflected-gaps") mode = Mode::reflected_gaps;
            if (arg == "--reflected-amounts") mode = Mode::reflected_amounts;
            if (mode != Mode::support) ++i;
        }
        if (argc > i+1 && std::string(argv[i]) == "--modulus") {
            modulus = std::stoi(argv[i+1]);
            if (modulus < 1) throw std::invalid_argument("positive modulus required");
            i += 2;
        }
        for (; i < argc; ++i) packed(std::stoi(argv[i]), modulus, mode);
    }
}
