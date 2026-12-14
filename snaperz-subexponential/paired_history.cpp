// Exact binary-path ratios and optimal interval counts. See paired-history.md.
#include <algorithm>
#include <charconv>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "local_history_measure.h"

namespace {
using snaperz::complexity::List;
using snaperz::complexity::Peak;
using snaperz::complexity::peak;

int number(std::string_view input) {
    int value;
    auto last = input.data()+input.size();
    auto result = std::from_chars(input.data(), last, value);
    if (result.ec != std::errc{} || result.ptr != last || value < 0)
        throw std::invalid_argument("expected nonnegative integer");
    return value;
}

// H[j][t] is the right endpoint of the bond containing mark j just
// after the previous row. Construct the whole phased lap, excluding
// the repeated root. Positions step directly by the paired swap rule.
std::vector<List> paths(int m, int cap) {
    std::vector<List> h(m);
    List s(m), out(m);
    std::iota(s.begin(), s.end(), 0);
    for (int t = 0; t < cap; ++t) {
        const int phase = ((m-1)^t)&1;
        for (int j = 0; j < m; ++j) {
            const bool right = (s[j]&1) != phase;
            h[j].push_back(s[j]+int(right));
            const int gap = j ? s[j]-s[j-1] : 4;
            if (right)
                out[j] = s[j]-int(gap == 2 || gap == 3);
            else
                out[j] = s[j]+int(gap <= 2 && (j+1 == m || s[j+1] > s[j]+1));
        }
        s.swap(out);
        if ((t&1) && s.back() == m-1) return h;
    }
    throw std::runtime_error("cap reached before a full lap");
}

// Exact cyclic substring names, one per start. Rank two successive
// equal-length pieces by stable counting sort, allowing overlap in
// the last round. Longer windows give no refinement after one lap.
List names(const List& h, int length) {
    const int p = int(h.size());
    List rank = h, next(p), order(p), temp(p);
    int alphabet = 1+*std::max_element(rank.begin(), rank.end());
    std::iota(order.begin(), order.end(), 0);
    length = std::min(p, length);
    for (int width = 1; width < length; width *= 2) {
        const int shift = std::min(width, length-width);
        for (int delta : {shift, 0}) {
            List count(alphabet+1);
            for (int t = 0; t < p; ++t) ++count[rank[t]+1];
            std::partial_sum(count.begin(), count.end(), count.begin());
            for (int t : order) temp[count[rank[(t+delta)%p]]++] = t;
            order.swap(temp);
        }
        int last = -1;
        alphabet = 0;
        for (int t : order) {
            if (last == -1 || rank[t] != rank[last] ||
                rank[(t+shift)%p] != rank[(last+shift)%p]) ++alphabet;
            next[t] = alphabet-1;
            last = t;
        }
        rank.swap(next);
    }
    return rank;
}

// Split just before the first time that every possible source
// contradicts its earlier predictions on this interval.
int pieces(const std::vector<List>& h, const std::vector<List>& ids,
           int begin, int count, int lookback) {
    const int p = int(h.front().size());
    const int end = begin+count;
    std::vector<List> seen;
    for (int j = begin; j < end; ++j)
        seen.emplace_back(1+*std::max_element(ids[j].begin(), ids[j].end()), -1);
    List failed(count);
    int start = 0, result = 1;
    for (int t = 0; t < p; ++t) {
        const int a = (t+p-lookback%p)%p;
        bool possible = false;
        for (int j = begin; j < end; ++j) {
            if (failed[j-begin]) continue;
            int& ref = seen[j-begin][ids[j][a]];
            if (ref < start) ref = t;
            for (int k = begin; k < end; ++k)
                if (h[k][t] != h[k][ref]) failed[j-begin] = 1;
            if (!failed[j-begin]) possible = true;
        }
        if (!possible) {
            ++result;
            start = t;
            std::fill(failed.begin(), failed.end(), 0);
            for (int j = begin; j < end; ++j) seen[j-begin][ids[j][a]] = t;
        }
    }
    return result;
}

void measure(const std::vector<List>& h, int radius) {
    const int m = int(h.size()), p = int(h.front().size());
    std::vector<List> ids;
    std::cout << "period " << p << '\n';
    for (int j = 0; j < m; ++j) {
        List bit(p+1), site(p+1);
        for (int t = 0; t < p; ++t) {
            bit[t] = 1+(h[j][(t+1)%p] > h[j][t]);
            int collision = j+1 < m && h[j][t] == h[j+1][t];
            site[(t+(m-1-j)%p)%p] = 1+h[j][t]-j-collision;
        }
        Peak x = peak(bit, j), y = peak(site, j);
        std::cout << "rank " << j << ' ' << x.d << ' ' << x.k << ' '
                  << y.d << ' ' << y.k << '\n';
        ids.push_back(names(h[j], 2*radius+1));
    }
    for (int count : {2, 3})
        for (int j = 0; j+count <= m; ++j)
            std::cout << "group " << count << ' ' << j << ' '
                      << pieces(h, ids, j, count, radius) << ' '
                      << pieces(h, ids, j, count, 2*radius) << '\n';
}

// One letter per peak in time order, including a possible peak at zero.
void arches(const std::vector<List>& h) {
    const int m = int(h.size()), p = int(h.front().size());
    std::cout << "period " << p << '\n';
    for (int j = 0; j < m; ++j) {
        List rises, durations, displacements, binary, plain;
        const List& x = h[j];
        for (int t = 0; t < p; ++t) {
            if (x[t] < x[(t+p-1)%p] || x[t] < x[(t+1)%p]) continue;
            int a = 1, b = 1;
            while (x[(t+p-a-1)%p] < x[(t+p-a)%p]) ++a;
            while (x[(t+b+1)%p] < x[(t+b)%p]) ++b;
            int tied = j+1 < m && x[t] == h[j+1][t];
            int blocked = j > 0 && x[t] == h[j-1][t]+2;
            rises.push_back(3*a+tied+blocked);
            durations.push_back(a+b);
            displacements.push_back(3*m+1+a-b);
            binary.push_back(2*a+tied);
            plain.push_back(a);
        }
        std::cout << "arches " << j << ' ' << rises.size();
        for (List* v : {&rises, &durations, &displacements, &binary, &plain}) {
            v->push_back(0);
            Peak d = peak(*v, j);
            std::cout << ' ' << d.d << ' ' << d.k;
        }
        std::cout << '\n';
    }
}
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::invalid_argument("usage: paired_history n radius|--arches cap");
        bool events = std::string_view(argv[2]) == "--arches";
        int n = number(argv[1]), r = events ? 0 : number(argv[2]), cap = number(argv[3]);
        constexpr int bound = std::numeric_limits<int>::max()/3;
        if (n < 2 || n%2 || n > bound || r > bound || cap > bound)
            throw std::invalid_argument("expected even positive width and 31-bit safe bounds");
        if (events) {
            if (n > bound/2) throw std::invalid_argument("width too large for climb codes");
            arches(paths(n/2, cap));
        } else {
            measure(paths(n/2, cap), r);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
