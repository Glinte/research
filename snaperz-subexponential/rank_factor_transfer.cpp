// Measure hidden right-support profiles on isolated head intervals.
// See rank-factor-transfer.md. This takes at least the whole literal lap.
#include <algorithm>
#include <charconv>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <vector>

#include "local_history_measure.h"

namespace {
using snaperz::complexity::List;
using snaperz::complexity::Peak;
using snaperz::complexity::peak;
using snaperz::complexity::suffix_array;

int number(std::string_view input) {
    int value;
    auto end = input.data()+input.size();
    auto r = std::from_chars(input.data(), end, value);
    if (r.ec != std::errc{} || r.ptr != end || value < 0)
        throw std::invalid_argument("expected nonnegative integer");
    return value;
}

// Use exactly the R neighboring letters on either side of a short interval.
// Equal length-R prefixes are consecutive in suffix order.
List names(List word, int radius) {
    const int p = int(word.size());
    radius = std::min(p, radius);
    if (!radius) return List(p);
    for (int i = 0; i < radius-1; ++i) word.push_back(word[i]);
    word.push_back(0);
    const int n = int(word.size());
    List sa = suffix_array(word, 1+*std::max_element(word.begin(), word.end()));
    List rank(n), cut(n);
    for (int r = 0; r < n; ++r) rank[sa[r]] = r;
    int common = 0;
    for (int i = 0; i < n-1; ++i) {
        const int j = sa[rank[i]-1];
        while (word[i+common] == word[j+common]) ++common;
        cut[rank[i]] = common < radius;
        if (common) --common;
    }
    List id(p);
    int group = 0;
    for (int r = 0; r < n; ++r) {
        group += cut[r];
        if (sa[r] < p) id[sa[r]] = group;
    }
    return id;
}

using Column = std::vector<unsigned char>;

// A suffix contributes one new factor at each length greater than its
// preceding LCP and no greater than the distance to the next separator.
Peak pool_peak(const List& text, int site) {
    Peak best{site};
    const int n = int(text.size());
    List sa = suffix_array(text, 4), rank(n), change(n+1);
    for (int r = 0; r < n; ++r) rank[sa[r]] = r;
    int common = 0, end = 0;
    for (int i = 0; i < n-1; ++i) {
        int j = sa[rank[i]-1];
        while (text[i+common] == text[j+common]) ++common;
        if (end < i) end = i;
        while (text[end] != 3) ++end;
        if (common < end-i) {
            ++change[common+1];
            --change[end-i+1];
        }
        if (common) --common;
    }
    int count = 0;
    for (int k = 1; k < n; ++k) {
        count += change[k];
        Peak candidate{site, count, k};
        if (best < candidate) best = candidate;
    }
    return best;
}

using End = std::pair<int, int>; // exterior context and phase of the adjacent 01 tick

struct Interval {
    End left, right;
    Column prefix, suffix;
};

using Group = std::set<std::pair<Column, int>>;

int conflict(const Group& group, const Column& word) {
    if (!group.empty()) {
        for (auto record : {&*group.begin(), &*group.rbegin()})
            if (!std::equal(word.begin(), word.end(), record->first.begin()))
                return record->second;
    }
    return -1;
}

// Remove both ends of a maximal matching. Among longer surviving profiles,
// incompatibility with a given prefix is visible at a lexicographic extreme.
int exempt(std::vector<Interval>& runs) {
    std::stable_sort(runs.begin(), runs.end(), [](const auto& a, const auto& b) {
        return a.prefix.size() > b.prefix.size();
    });
    std::map<End, Group> left, right;
    int count = 0;
    for (int j = 0; j < int(runs.size()); ++j) {
        const auto& v = runs[j];
        int k = conflict(left[v.left], v.prefix);
        if (k < 0) k = conflict(right[v.right], v.suffix);
        if (k >= 0) {
            const auto& u = runs[k];
            left[u.left].erase({u.prefix, k});
            right[u.right].erase({u.suffix, k});
            count += 2;
        } else {
            left[v.left].insert({v.prefix, j});
            right[v.right].insert({v.suffix, j});
        }
    }
    return count;
}

struct Count {
    int intervals = 0, hidden = 0;
    int long_count = 0, long_ticks = 0, errors = 0, exemptions = 0;
    Peak ratio{0};
};

Count measure(const Column& left, const Column& here, const Column& right,
              int site, int radius, int modulus) {
    const int p = int(here.size());
    List word(p);
    for (int t = 0; t < p; ++t) word[t] = 1+2*left[t]+int(here[t]>0);
    const List id = names(std::move(word), radius);
    using Key = std::tuple<int, End, End>;
    std::map<Key, std::map<Column, int>> groups;
    std::vector<Interval> runs;
    Count result;
    List pooled;
    // The packed input at zero cannot be in a 01 interval.
    for (int t = 0; t < p; ) {
        if (left[t] || !here[t]) {
            ++t;
            continue;
        }
        const int a = t;
        while (t < p && !left[t] && here[t]) ++t;
        ++result.intervals;
        result.hidden += t-a;
        End before{id[(a+p-radius%p)%p], a%modulus};
        End after{id[t%p], (t-1)%modulus};
        Column marks;
        for (int b = a; b < t; ++b) marks.push_back(!right[b]);
        if (t-a > radius) {
            ++result.long_count;
            result.long_ticks += t-a;
            runs.push_back({before, after, marks, Column(marks.rbegin(), marks.rend())});
            for (int mark : marks) pooled.push_back(1+mark);
            pooled.push_back(3);
        } else {
            ++groups[{t-a, before, after}][marks];
        }
    }
    for (const auto& entry : groups) {
        int most = 0;
        for (const auto& [marks, count] : entry.second) {
            most = std::max(most, count);
            result.errors += count;
        }
        result.errors -= most;
    }
    pooled.push_back(0);
    result.exemptions = exempt(runs);
    result.ratio = pool_peak(pooled, site);
    return result;
}

void run(int n, int radius, int cap, int modulus) {
    if (modulus < 1) throw std::invalid_argument("expected positive modulus");
    if (n < 1 || n > 255 || cap < 1 || cap > 3000000)
        throw std::invalid_argument("expected width 1..255 and lap cap 1..3000000");
    std::vector<Column> columns(n);
    List x(n);
    x[0] = n;
    int p = 0;
    do {
        if (p == cap) throw std::runtime_error("cap reached before a full lap");
        for (int i = 0; i < n; ++i) columns[i].push_back(x[i]);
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
        ++p;
    } while (x[0] != n);
    List head;
    for (int t = 0; t < p; ++t)
        head.push_back(1+2*columns[0][t]+(n>1 && columns[1][t]));
    head.push_back(0);
    const Peak root = peak(head, 0);
    std::cout << "head " << p << ' ' << root.d << ' ' << root.k << '\n';
    for (int i = 1; i < n-1; ++i) {
        Count r = measure(columns[i-1], columns[i], columns[i+1], i, radius, modulus);
        std::cout << i << ' ' << r.intervals << ' ' << r.hidden << ' '
                  << r.long_count << ' ' << r.long_ticks << ' ' << r.errors << ' '
                  << r.exemptions << ' '
                  << r.ratio.d << ' ' << r.ratio.k << '\n';
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4 && argc != 5)
            throw std::invalid_argument("usage: transfer width radius cap [modulus]");
        run(number(argv[1]), number(argv[2]), number(argv[3]),
            argc == 5 ? number(argv[4]) : 1);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
