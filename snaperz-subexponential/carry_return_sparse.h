// Exact binary factor complexity from the sorted zero-based positions of ones.
// See carry-return-patterns.md. The word length must fit in int with room for +2.
#pragma once

#include <cstdlib>
#include <limits>
#include <stdexcept>
#include "local_history_measure.h"

namespace snaperz::complexity {

inline Peak sparse_peak(const List& ones, int length, int site) {
    if (length < 0 || length > std::numeric_limits<int>::max()-2)
        throw std::invalid_argument("invalid word length");
    const int m = int(ones.size());
    Peak best{site};
    if (!m) return Peak{site, int(length > 0), 1};
    if (ones[0] < 0 || ones.back() >= length)
        throw std::invalid_argument("one outside the word");
    auto gap = [&](int i) { return (i+1 < m ? ones[i+1] : length) - ones[i]; };

    // Suffixes starting at ones sort by decreasing first differing gap.
    // The last one supplies the unique terminal symbol.
    List letters(m);
    for (int i = 0; i+1 < m; ++i) {
        letters[i] = gap(i);
        if (letters[i] <= 0) throw std::invalid_argument("ones out of order");
    }
    List values(letters.begin(), letters.end()-1);
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
    for (int i = 0; i+1 < m; ++i)
        letters[i] = int(values.end()-std::lower_bound(values.begin(), values.end(), letters[i]));
    auto sa = suffix_array(letters, int(values.size())+1);
    List rank(m), lcp(m);
    for (int i = 0; i < m; ++i) rank[sa[i]] = i;
    int common = 0;
    for (int i = 0; i+1 < m; ++i) {
        int j = sa[rank[i]-1];
        while (letters[i+common] == letters[j+common]) ++common;
        lcp[rank[i]] = ones[i+common]-ones[i] + std::min(gap(i+common), gap(j+common));
        if (common) --common;
    }

    // A compact trie edge contributes [a,b] convolved with [0,z].
    // Store the four signed second differences at their absolute positions.
    List changes;
    changes.reserve(8*ones.size()+4);
    auto add_edge = [&](int a, int b, int z) {
        changes.push_back(a);
        changes.push_back(-b-1);
        changes.push_back(-a-z-1);
        changes.push_back(b+z+2);
    };
    struct Node { int depth, zeros; };
    std::vector<Node> stack{{0, 0}};
    auto close_to = [&](int depth) {
        while (stack.back().depth > depth) {
            Node v = stack.back();
            stack.pop_back();
            if (stack.back().depth < depth) stack.push_back({depth, 0});
            add_edge(stack.back().depth+1, v.depth, v.zeros);
            stack.back().zeros = std::max(stack.back().zeros, v.zeros);
        }
    };
    for (int r = 0; r < m; ++r) {
        int i = sa[r];
        close_to(lcp[r]);
        stack.push_back({length-ones[i], i ? gap(i-1)-1 : ones[i]});
    }
    close_to(0);
    int zeros = std::max(stack[0].zeros, gap(m-1)-1);
    if (zeros) add_edge(1, zeros, 0);

    // On each affine piece d(k)/k is monotone. Test both endpoints.
    std::sort(changes.begin(), changes.end(), [](int a, int b) {
        return std::abs(a) < std::abs(b);
    });
    int k = 0;
    std::int64_t count = 0, slope = 0;
    auto visit = [&](int end) {
        count += (end-k)*slope;
        k = end;
        Peak candidate{site, int(count), k};
        if (best < candidate) best = candidate;
    };
    for (std::size_t i = 0; i < changes.size();) {
        int next = std::abs(changes[i]);
        if (next-1 > k) visit(std::min(length, next-1));
        if (next > length) break;
        while (i < changes.size() && std::abs(changes[i]) == next)
            slope += changes[i++] > 0 ? 1 : -1;
        visit(next);
    }
    return best;
}

} // namespace snaperz::complexity
