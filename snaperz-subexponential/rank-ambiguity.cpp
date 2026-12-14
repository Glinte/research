// Measure the two-mask ambiguity bound of rank-ambiguity.md.
// g++ -O3 -std=c++17 rank-ambiguity.cpp -o /tmp/amb
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Bits = std::uint64_t;
using List = std::vector<int>;

struct Tick {
    Bits mask, surplus;
};

std::vector<Tick> lap(int n) {
    if (n < 2 || n > 63) throw std::invalid_argument("use widths 2 to 63");
    List x(n+2), y(n+2);
    x[1] = n;
    std::vector<Tick> out;
    do {
        Bits support = 0, surplus = 0;
        for (int j = 1; j <= n; ++j) {
            support |= Bits(x[j] > 0) << (j-1);
            surplus |= Bits(x[j] > 1) << (j-1);
            y[j] = x[j] ? 1-(x[j-1] > 0)+x[j]*(x[j+1] > 0)
                        : std::max(0, x[j-1]-1);
        }
        out.push_back({support & (support << 1), surplus});
        x.swap(y);
    } while (x[1] != n);
    return out;
}

struct Runs {
    List names, reflected, eta;
};

Runs read(const std::vector<Tick>& ticks, int j) {
    const Bits left = Bits(1) << j, right = left << 1;
    std::unordered_map<std::string, int> names;
    Runs out;
    // Start just after the last left run, so the first gap includes
    // all trailing zeros. A left run finishes exactly on a left-only hit.
    int p = ticks.size(), start = p;
    while (!(ticks[start-1].mask & left)) --start;
    std::string gap;
    int b = 0;
    for (int i = start-p; i < start; ++i) {
        Tick tick = ticks[i < 0 ? i+p : i];
        bool c = tick.mask & right;
        if (!(tick.mask & left)) {
            gap.push_back(char(c));
            continue;
        }
        ++b;
        if (c) continue;
        bool gain = gap.find(char(1)) != std::string::npos;
        out.reflected.push_back(gain ? gap.back() : int(b == 1));
        out.eta.push_back(bool(tick.surplus & left));
        gap.push_back(char(b+1));
        out.names.push_back(names.emplace(gap, names.size()).first->second);
        gap.clear();
        b = 0;
    }
    int r = out.names.size();
    for (int i = 0; i < r; ++i) {
        if (out.eta[i]-out.eta[i ? i-1 : r-1] != out.reflected[i]-out.reflected[r-1-i])
            throw std::logic_error("wrong transfer difference");
    }
    std::reverse(out.reflected.begin(), out.reflected.end());
    return out;
}

// Replace the names of length-k blocks by exact names of length-2k blocks.
List doubled(const List& ids, int k) {
    int m = int(ids.size())-k, size = 1+*std::max_element(ids.begin(), ids.end());
    List first(m), second(m), counts(size), result(m);
    for (int i = 0; i < m; ++i) first[i] = i;
    for (int offset : {k, 0}) {
        std::fill(counts.begin(), counts.end(), 0);
        for (int i : first) ++counts[ids[i+offset]];
        int sum = 0;
        for (int& v : counts) {
            int old = v;
            v = sum;
            sum += old;
        }
        for (int i : first) second[counts[ids[i+offset]]++] = i;
        first.swap(second);
    }
    int last = -1, name = -1;
    for (int i : first) {
        if (last < 0 || ids[i] != ids[last] || ids[i+k] != ids[last+k]) ++name;
        result[i] = name;
        last = i;
    }
    return result;
}

struct Score {
    int peak = 0, site = -1, scale = 0, first = -1, largest = 0;
};

// Count failures of a two-step shift separately on the
// two words. A window is retained only if it fails on both words.
List mismatches(const List& v) {
    List sums(v.size()+1);
    for (int i = 0; i < int(v.size()); ++i)
        sums[i+1] = sums[i]+(i >= 2 && v[i] != v[i-2]);
    return sums;
}

void measure(const Runs& w, int site, Score& score, bool check, bool filter) {
    List a = mismatches(w.names), b = mismatches(w.reflected);
    List ids = w.names;
    for (int k = 1; k < int(ids.size()); k *= 2) {
        ids = doubled(ids, k);
        List values(ids.size()), mark(ids.size());
        auto keep = [&](int i) {
            return !filter || (a[i+2*k] != a[i+2] && b[i+2*k] != b[i+2]);
        };
        bool conflict = false;
        for (int i = 0; i < int(ids.size()); ++i) {
            if (values[ids[i]] && values[ids[i]] != (1 << w.reflected[i+k]))
                conflict = true;
            values[ids[i]] |= 1 << w.reflected[i+k];
        }
        // Excluded windows can become aperiodic at the next scale.
        // Early stopping therefore uses the unfiltered conflicts.
        std::fill(values.begin(), values.end(), 0);
        for (int i = 0; i < int(ids.size()); ++i) if (keep(i))
            values[ids[i]] |= 1 << w.reflected[i+k];
        int total = 0;
        for (int i = 0; i < int(ids.size()); ++i) {
            mark[i] = keep(i) && values[ids[i]] == 3;
            if (check) {
                bool exact = false;
                for (int h = 0; h < int(ids.size()); ++h)
                    if (keep(i) && keep(h) && w.reflected[i+k] != w.reflected[h+k] &&
                        std::equal(w.names.begin()+i, w.names.begin()+i+2*k,
                                   w.names.begin()+h)) {
                        exact = true;
                        break;
                    }
                if (mark[i] != exact) throw std::logic_error("bad ambiguity mark");
            }
            total += mark[i];
            if (i >= k) total -= mark[i-k];
            if (total > score.peak) {
                score.peak = total;
                score.site = site;
                score.scale = k;
                score.first = std::max(0,i-k+1)+k;
            }
        }
        if (!conflict) break;
        if (*std::max_element(mark.begin(), mark.end()))
            score.largest = std::max(k,score.largest);
    }
}

#ifndef RANK_AMBIGUITY_LIBRARY
int main(int argc, char** argv) {
    bool check = false, filter = true;
    std::cout << "width period peak site k start last_k\n";
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--check") {
            check = true;
            continue;
        }
        if (std::string(argv[i]) == "--all") {
            filter = false;
            continue;
        }
        int n = std::stoi(argv[i]);
        auto ticks = lap(n);
        Score s;
        for (int j = 1; j < n-1; ++j)
            measure(read(ticks,j), j, s, check, filter);
        std::cout << n << ' ' << ticks.size() << ' ' << s.peak << ' ' << s.site
                  << ' ' << s.scale << ' ' << s.first << ' ' << s.largest << std::endl;
    }
}
#endif
