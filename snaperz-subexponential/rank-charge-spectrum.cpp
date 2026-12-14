// Exact cyclic factor ratios from charge event times. See rank-charge-spectrum.md.
#include "local_history_measure.h"

#include <array>
#include <charconv>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string_view>

namespace {
using snaperz::complexity::List;
using snaperz::complexity::Peak;
using snaperz::complexity::suffix_array;

struct Event {
    int t, value;
};
using Events = std::vector<Event>;

struct Scores {
    int count = 0;
    Peak short_peak{0}, long_peak{0};
};

Scores scores(const Events& events, int p, int cutoff) {
    // At k > p the cyclic count is constant. Include cutoff even if > p.
    const int m = int(events.size());
    if (!m) return {1, Peak{0, 1, 1}, Peak{0, 1, cutoff}};
    List gap(m), order(m);
    for (int i = 0; i < m; ++i)
        gap[i] = (i+1 == m ? p+events[0].t : events[i+1].t) - events[i].t;
    std::iota(order.begin(), order.end(), 0);
    auto less = [&](int i, int j) {
        if (events[i].value != events[j].value) return events[i].value < events[j].value;
        return gap[i] > gap[j];  // Zero comes before every event.
    };
    std::sort(order.begin(), order.end(), less);
    List text(2*m+1);
    int alphabet = 0;
    for (int i = 0; i < m; ++i) {
        if (!i || less(order[i-1], order[i])) ++alphabet;
        text[order[i]] = text[order[i]+m] = alphabet;
    }
    List sa = suffix_array(text, alphabet+1), lcp(2*m+1), rank(2*m);
    for (int r = 1; r <= 2*m; ++r) rank[sa[r]] = r;
    for (int i = 0, h = 0; i < 2*m; ++i) {
        int j = sa[rank[i]-1];
        while (text[i+h] == text[j+h]) ++h;
        lcp[rank[i]] = h;
        if (h) --h;
    }

    // Add min(max(k-d,0),h) as two changes of slope.
    std::vector<std::pair<int, int>> slopes;
    auto add = [&](int d, int h) {
        if (d < p) slopes.emplace_back(d, 1);
        if (d+h < p) slopes.emplace_back(d+h, -1);
    };
    add(0, *std::max_element(gap.begin(), gap.end())-1);

    // Stack entries hold the LCP with the next group and maximum preceding gap.
    std::vector<std::pair<int, int>> stack;
    auto merge = [&](int d) {
        int g = stack.back().second;
        stack.pop_back();
        while (!stack.empty() && stack.back().first >= d) {
            auto [depth, left] = stack.back();
            stack.pop_back();
            add(depth, std::min(left, g));
            g = std::max(left, g);
        }
        stack.emplace_back(d, g);
    };
    int previous = -1, matched = m;
    for (int r = 1; r <= 2*m; ++r) {
        matched = std::min(matched, lcp[r]);
        const int i = sa[r];
        if (i >= m) continue;
        if (previous >= 0) {
            const int a = (i+matched)%m, b = (previous+matched)%m;
            // Complete event tokens, then the part of the next gap in common.
            int d = (i+matched >= m ? p : 0) + events[a].t-events[i].t;
            if (matched < m && events[a].value == events[b].value)
                d += std::min(gap[a], gap[b]);
            merge(d);
        }
        stack.emplace_back(p, gap[(i+m-1)%m]);
        matched = m;
        previous = i;
    }
    merge(0);

    // Between slope changes the ratio is monotone. Include the two endpoints.
    const int boundary = std::min(p, cutoff);
    slopes.emplace_back(1, 0);
    slopes.emplace_back(boundary, 0);
    slopes.emplace_back(p, 0);
    std::sort(slopes.begin(), slopes.end());
    Scores result;
    int last = 0, count = 1, slope = 0;
    for (auto [k, delta] : slopes) {
        count += (k-last)*slope;
        last = k;
        if (k == boundary) result.count = count;
        if (k) {
            Peak candidate{0, count, k};
            if (k <= boundary && result.short_peak < candidate) result.short_peak = candidate;
            if (k >= boundary && result.long_peak < candidate) result.long_peak = candidate;
        }
        slope += delta;
    }
    if (p < cutoff) result.long_peak.k = cutoff;
    return result;
}

int lap(int n, int first, int end, std::vector<Events>& sites, int stride = 1) {
    List x(n+1), birth(n), charge(n);
    x[0] = n;
    int p = 0;
    do {
        for (int i = first; i < end; i += stride) {
            if (!x[i] && x[i-1] > 1) {
                charge[i] = 1-x[i-1];
                birth[i] = p;
            } else if (x[i] && x[i-1]) {
                ++charge[i];
                if (!x[i+1] && charge[i]) sites[i].push_back({birth[i], charge[i]});
            }
        }
        for (int j = n-1; j > 0; --j) {
            if (!x[j-1]) continue;
            if (x[j]) {
                ++x[j-1];
                --x[j];
            } else {
                x[j] = x[j-1]-1;
                x[j-1] = 1;
            }
        }
        if (++p > 1000000000) throw std::length_error("period exceeds index limit");
    } while (x[0] != n);
    return p;
}

Events joint(const std::vector<Events>& sites, int first, int width, int p) {
    if (width == 1) return sites[first];
    Events out;
    List cursor(width);
    std::map<std::array<int, 8>, int> names;
    for (;;) {
        int t = p;
        for (int j = 0; j < width; ++j) {
            const auto& g = sites[first+j];
            if (cursor[j] < int(g.size())) t = std::min(t, g[cursor[j]].t);
        }
        if (t == p) return out;
        std::array<int, 8> letters{};
        for (int j = 0; j < width; ++j) {
            const auto& g = sites[first+j];
            if (cursor[j] < int(g.size()) && g[cursor[j]].t == t)
                letters[j] = g[cursor[j]++].value;
        }
        const int id = names.emplace(letters, int(names.size())+1).first->second;
        out.push_back({t, id});
    }
}

int number(std::string_view s) {
    int x;
    const auto end = s.data()+s.size();
    auto [ptr, error] = std::from_chars(s.data(), end, x);
    return ptr == end && error == std::errc{} ? x : -1;
}

// For the two positive comparisons reflect transitions by t -> -1-t.
// The signed comparison provides a baseline on exactly the same lap.
Events difference(const Events& a, const Events& b, int p, bool positive, bool reflect) {
    Events out;
    size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
        int first = i < a.size() ? a[i].t : p;
        size_t k = j;
        int second = p;
        if (j < b.size()) {
            if (reflect) k = b.size() - 1 - j;
            second = reflect ? p - 1 - b[k].t : b[k].t;
        }
        int tick = std::min(first, second);
        int left = 0, right = 0;
        if (first == tick) left = a[i++].value;
        if (second == tick) {
            right = b[k].value;
            ++j;
        }
        int d = positive ? std::max(0, left) - std::max(0, right) : left - right;
        if (d) out.push_back({tick, d});
    }
    return out;
}

int pair_scores(int n, int i, int j) {
    if (n < 3 || n > 32768 || i < 1 || i >= j || j >= n) {
        std::cerr << "usage: rank-charge-spectrum --birth-pair n i j  (1 <= i < j < n)\n";
        return 2;
    }
    std::vector<Events> sites(n);
    const int p = lap(n, i, j + 1, sites, j - i);
    const char* labels[] = {"signed", "positive", "reflected"};
    for (int kind = 0; kind < 3; ++kind) {
        const auto v = difference(sites[i], sites[j], p, kind > 0, kind == 2);
        auto [count, a, b] = scores(v, p, 2*n);
        std::cout << n << ' ' << p << ' ' << i << ' ' << j << ' ' << labels[kind]
                  << ' ' << v.size() << ' ' << count << ' ' << a.d << ' ' << a.k
                  << ' ' << b.d << ' ' << b.k << '\n';
    }
    return 0;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc == 5 && std::string_view(argv[1]) == "--birth-pair")
        return pair_scores(number(argv[2]), number(argv[3]), number(argv[4]));
    const int n = argc >= 3 ? number(argv[1]) : 0;
    const int width = argc >= 3 ? number(argv[2]) : 0;
    const int first = argc == 4 ? number(argv[3]) : 1;
    if (argc > 4 || n < 2 || n > 32768 || first < 1 || width < 1 || width > 8 ||
        first > n-width) {
        std::cerr << "usage: rank-charge-spectrum n width [first]  (width 1..8)\n";
        return 2;
    }
    const int end = argc == 4 ? first+width : n;
    std::vector<Events> sites(n);
    const int p = lap(n, first, end, sites);
    for (int i = first; i+width <= end; ++i) {
        const auto v = joint(sites, i, width, p);
        auto [count, a, b] = scores(v, p, 2*n);
        std::cout << n << ' ' << p << ' ' << i << ' ' << v.size() << ' ' << count
                  << ' ' << a.d << ' ' << a.k << ' ' << b.d << ' ' << b.k << '\n';
    }
}
