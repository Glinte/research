// Exact one-sided repetition scales for two annotations of a shared word.
// All three inputs use nonnegative symbol IDs. Space also depends on the
// largest symbol, so compress sparse alphabets before calling.
#pragma once

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace snaperz::repetition {
using std::vector;

// Exact names of all aligned and unaligned blocks of each power-of-two length.
class Blocks {
    int n;
    vector<vector<int>> names;

public:
    explicit Blocks(const vector<int>& word) : n(word.size()), names{word} {
        int classes = *std::max_element(word.begin(), word.end()) + 1;
        for (int h = 1; h <= n/2; h *= 2) {
            const auto& old = names.back();
            int len = n-2*h+1;
            vector<int> order(len), tmp(len), next(len), counts(classes);
            std::iota(order.begin(), order.end(), 0);
            for (int offset : {h, 0}) {
                std::fill(counts.begin(), counts.end(), 0);
                for (int i : order) ++counts[old[i+offset]];
                std::partial_sum(counts.begin(), counts.end(), counts.begin());
                for (int k = len; k-- > 0;) {
                    int i = order[k];
                    tmp[--counts[old[i+offset]]] = i;
                }
                order.swap(tmp);
            }
            classes = 1;
            for (int k = 1; k < len; ++k) {
                int i = order[k-1], j = order[k];
                classes += old[i] != old[j] || old[i+h] != old[j+h];
                next[j] = classes-1;
            }
            names.push_back(std::move(next));
        }
    }

    bool same(int i, int d, int level) const {
        int j = i+d-(1<<level);
        const auto& ids = names[level];
        return ids[i] == ids[i+d] && ids[j] == ids[j+d];
    }

    int left(int i, int d) const {
        for (int level = int(names.size()); level-- > 0;) {
            int k = i-(1<<level);
            if (k >= 0 && names[level][k] == names[level][k+d]) i = k;
        }
        return i;
    }

    int right(int i, int d) const {
        for (int level = int(names.size()); level-- > 0;) {
            int k = i+(1<<level);
            if (k <= n-d && names[level][i] == names[level][i+d]) i = k;
        }
        return i;
    }
};

struct Result {
    int scale = 1;
    int a = 0, b = 0, shift = 0;
};

// Visit each maximal interval longer than three copies of its period.
// The period need not be primitive.
template<typename Visit>
void cubes(const vector<int>& word, Visit visit) {
    const int n = word.size();
    if (n < 4) return;
    Blocks blocks(word);
    for (int level = 0; (1<<level) <= (n-1)/3; ++level) {
        for (int d = 1<<level; d < (2<<level) && d <= (n-1)/3; ++d) {
            for (int seam = 0; seam <= n-2*d;) {
                if (!blocks.same(seam, d, level)) {
                    seam += d;
                    continue;
                }
                int start = blocks.left(seam, d);
                int end = blocks.right(seam+d, d)+d;
                if (end-start > 3*d) visit(blocks, start, end, d);
                seam = ((end-d)/d+1)*d;
            }
        }
    }
}

// On each period-d interval trim c*d letters from both ends. In each
// piece at least one annotation must have period q*d for some q <= c.
inline Result repeat_scale(const vector<int>& word, const vector<int>& left,
                           const vector<int>& right, int pieces = 1) {
    if (left.size() != word.size() || right.size() != word.size())
        throw std::invalid_argument("annotation length mismatch");
    if (pieces < 1) throw std::invalid_argument("expected a positive piece count");
    if (word.size() < 4) return {};
    Blocks a(left), b(right);
    Result worst;
    cubes(word, [&](const Blocks&, int start, int end, int d) {
        while (3LL*worst.scale*d < end-start) {
            int lo = start+worst.scale*d, hi = end-worst.scale*d;
            // A suffix of a legal piece stays legal. Greedily take
            // the longest legal prefix at each cut.
            for (int j = 0; j < pieces && lo < hi; ++j) {
                int stop = lo;
                for (int q = 1; q <= worst.scale && stop < hi; ++q) {
                    int p = q*d;
                    if (hi-lo <= p) {
                        stop = hi;
                        break;
                    }
                    stop = std::max(stop, a.right(lo, p)+p);
                    if (stop < hi) stop = std::max(stop, b.right(lo, p)+p);
                }
                lo = stop;
            }
            if (lo >= hi) break;
            worst = {worst.scale+1, start+1, end, d};
        }
    });
    return worst;
}

} // namespace snaperz::repetition
