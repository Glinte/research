// Maximum number of distinct length-k factors divided by k.
#pragma once

#include <algorithm>
#include <cstdint>
#include <vector>

namespace snaperz::complexity {
using List = std::vector<int>;

// SA-IS. The final zero is unique and smaller than every ordinary symbol.
inline List suffix_array(const List& text, int alphabet) {
    const int n = int(text.size());
    if (n == 1) return {0};
    std::vector<unsigned char> small(n);
    small.back() = 1;
    for (int i = n - 2; i >= 0; --i)
        small[i] = text[i] == text[i+1] ? small[i+1] : text[i] < text[i+1];
    auto lms = [&](int i) { return i > 0 && small[i] && !small[i-1]; };

    List starts(alphabet+1), positions, sa(n);
    for (int c : text) ++starts[c+1];
    for (int c = 1; c <= alphabet; ++c) starts[c] += starts[c-1];
    for (int i = 1; i < n; ++i)
        if (lms(i)) positions.push_back(i);

    // Seed the ends of the symbol buckets, then insert preceding large
    // suffixes from the left and preceding small suffixes from the right.
    auto induce = [&](const List& order) {
        std::fill(sa.begin(), sa.end(), -1);
        List cursor = starts;
        for (auto it = order.rbegin(); it != order.rend(); ++it)
            sa[--cursor[text[*it]+1]] = *it;
        cursor = starts;
        for (int j = 0; j < n; ++j) {
            int i = sa[j]-1;
            if (i >= 0 && !small[i]) sa[cursor[text[i]]++] = i;
        }
        cursor = starts;
        for (int j = n-1; j >= 0; --j) {
            int i = sa[j]-1;
            if (i >= 0 && small[i]) sa[--cursor[text[i]+1]] = i;
        }
    };
    induce(positions);
    if (positions.size() == 1) return sa;

    // Equal blocks agree through the next LMS position, inclusive.
    // Two LMS starts are never adjacent, so i/2 identifies a start.
    List names(n/2 + 1);
    int last = -1, name = -1;
    for (int i : sa) {
        if (!lms(i)) continue;
        if (last == -1) {
            ++name;
        } else {
            for (int k = 0; ; ++k) {
                if (text[i+k] != text[last+k] || small[i+k] != small[last+k]) {
                    ++name;
                    break;
                }
                if (k && lms(i+k)) break;
            }
        }
        names[i/2] = name;
        last = i;
    }
    List reduced;
    for (int i : positions) reduced.push_back(names[i/2]);
    List order;
    if (name+1 == int(positions.size())) {
        order.resize(positions.size());
        for (int i : positions) order[names[i/2]] = i;
    } else {
        order = suffix_array(reduced, name+1);
        for (int& i : order) i = positions[i];
    }
    induce(order);
    return sa;
}

struct Peak {
    int site, d = 0, k = 1;

    bool operator<(const Peak& other) const {
        return std::int64_t(d)*other.k < std::int64_t(other.d)*k;
    }
};

inline Peak peak(const List& text, int site) {
    const int length = int(text.size())-1;  // exclude sentinel
    Peak best{site};
    if (!length) return best;
    const int alphabet = 1 + *std::max_element(text.begin(), text.end());
    auto sa = suffix_array(text, alphabet);
    List rank(length), histogram(length);
    for (int r = 1; r <= length; ++r) rank[sa[r]] = r;

    // Kasai's scan. The sentinel suffix precedes the first real suffix.
    int common = 0;
    for (int i = 0; i < length; ++i) {
        int j = sa[rank[i]-1];
        while (text[i+common] == text[j+common]) ++common;
        ++histogram[common];
        if (common) --common;
    }
    int count = 0;
    for (int k = 1; k <= length; ++k) {
        count += histogram[k-1];
        // Of the suffixes with LCP < k, exactly k-1 are too short.
        Peak candidate{site, count-(k-1), k};
        if (best < candidate) best = candidate;
    }
    return best;
}

} // namespace snaperz::complexity
