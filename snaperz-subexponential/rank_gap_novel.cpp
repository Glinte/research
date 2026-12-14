// Private nonconstant factors on the bisection tree of a packed lap.
// See rank-gap-novel.md. This diagnostic generates the entire lap.
#include "local_history_measure.h"

#include <array>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {
using snaperz::complexity::List;
using snaperz::complexity::suffix_array;
using Word = std::vector<unsigned char>;

struct Count {
    int k = 1, left = 0, right = 0;

    int common_bound() const { return std::min(left, right); }

    bool operator<(const Count& other) const {
        return std::int64_t(common_bound())*other.k <
               std::int64_t(other.common_bound())*k;
    }
};

Count private_factors(const Word& word, int start, int length) {
    // All ordinary symbols exceed the separator and sentinel.
    const int mid = length/2, end = length+1;
    List text;
    text.reserve(length+2);
    for (int i = 0; i < length; ++i) {
        if (i == mid) text.push_back(1);
        text.push_back(word[start+i]+2);
    }
    text.push_back(0);
    List sa = suffix_array(text, 10), rank(end+1), lcp(end+1);
    for (int r = 0; r <= end; ++r) rank[sa[r]] = r;
    for (int i = 0, h = 0; i < end; ++i) {
        const int j = sa[rank[i]-1];
        while (text[i+h] == text[j+h]) ++h;
        lcp[rank[i]] = h;
        if (h) --h;
    }
    // A real suffix owns lengths longer than all previous matches.
    // Also remove any match on the opposite side to its right in SA
    // order, and all constant prefixes. The rest form one interval.
    List run(end+1, 1);
    for (int i = end-1; i >= 0; --i)
        if (text[i] == text[i+1]) run[i] += run[i+1];
    std::array<List, 2> changes{List(length+2), List(length+2)};
    int opposite = 0;
    for (int r = end; r >= 2; --r) {
        const int i = sa[r], side = i > mid;
        if (r < end) {
            if ((sa[r+1] > mid) != side) opposite = lcp[r+1];
            else opposite = std::min(opposite, lcp[r+1]);
        }
        const int first = std::max({run[i], lcp[r], opposite})+1;
        const int last = (side ? end : mid)-i;
        if (first <= last) {
            ++changes[side][first];
            --changes[side][last+1];
        }
    }
    Count best, current;
    for (int k = 1; k <= mid; ++k) {
        current.k = k;
        current.left += changes[0][k];
        current.right += changes[1][k];
        if (best < current) best = current;
    }
    return best;
}

// A suffix left in the list has an earlier (start,site) pair. Its two
// neighbors give the longest earlier match when it is removed.
void pooled_phrases(const std::vector<Word>& words, int period) {
    if (words.size()*std::size_t(period+1) >= std::numeric_limits<int>::max()-1)
        throw std::length_error("pooled text too long for suffix array");
    const int stride = period+1;
    List text;
    text.reserve(words.size()*stride+1);
    for (const auto& w : words) {
        for (auto c : w) text.push_back(c+2);
        text.push_back(1);
    }
    const int end = int(text.size());
    text.push_back(0);
    List left(end+1), right(end+1, -1), lcp(end+1);
    {
        auto sa = suffix_array(text, 10);
        for (int r = 1; r <= end; ++r) {
            left[sa[r]] = sa[r-1];
            right[sa[r-1]] = sa[r];
        }
    }
    for (int i = 0, h = 0; i < end; ++i) {
        const int j = left[i];
        while (text[i+h] == text[j+h]) ++h;
        lcp[i] = h;
        if (h) --h;
    }
    const int n = int(words.size());
    for (int t = period-1; t >= 0; --t) {
        for (int j = n-1; j >= 0; --j) {
            const int i = j*stride+t, a = left[i], b = right[i];
            right[a] = b;
            if (b >= 0) {
                left[b] = a;
                const int match = std::max(lcp[i], lcp[b]);
                lcp[b] = std::min(lcp[i], lcp[b]);
                lcp[i] = match;
            }
        }
    }
    // A match reaching a separator leaves an unfinished final phrase.
    for (int j = 0; j < n; ++j) {
        std::cout << n << ' ' << j;
        for (int t = 0; t < period; ) {
            int change = t+1;
            while (change < period && words[j][change] == words[j][t]) ++change;
            const int match = lcp[j*stride+t];
            if (change == period || match >= period-t) break;
            t = std::max(change, t+match)+1;
            std::cout << ' ' << t;
        }
        std::cout << '\n';
    }
}

struct Range {
    int a, b;
};

struct Record {
    Count count;
    int start = 0, length = 0, site = 0, a = 0, b = 0, left = 0, right = 0;
};

class Scan {
    int n, period = 0;
    Word rows;
    std::vector<Word> words;
    std::vector<Record> best;

    void lap() {
        List x(n), bits(n+2);
        do {
            if (period >= std::numeric_limits<int>::max()-3)
                throw std::length_error("lap too long for suffix array");
            ++period;
            for (int i = 1; i < n; ++i) {
                if (x[i] == x[i-1]+1) --x[i];
                else if (x[i] == x[i-1] && (i+1 == n || x[i+1] > x[i])) ++x[i];
            }
            rows.insert(rows.end(), x.begin(), x.end());
            std::fill(bits.begin(), bits.end(), 0);
            for (int i : x) bits[i+1] = 1;
            for (int j = 0; j < n; ++j)
                words[j].push_back(bits[j+1]+2*bits[j+2]+4*bits[j]*bits[j+1]);
        } while (x.back());
    }

    std::vector<Range> ranges(int first, int last) const {
        List hit(n+1), visit(n, -1);
        for (int t = first; t < last; ++t) {
            const auto* x = rows.data()+std::size_t(t)*n;
            for (int i = 0; i < n; ++i) {
                visit[x[i]] = i;
                if (i && x[i]-x[i-1] <= 1) hit[i] = 1;
            }
        }
        std::vector<Range> component(n), result(n, {-1, -1});
        for (int a = 0, b; a < n; a = b) {
            b = a+1;
            while (hit[b]) ++b;
            std::fill(component.begin()+a, component.begin()+b, Range{a, b});
        }
        for (int j = 0; j < n; ++j)
            if (visit[j] >= 0) result[j] = component[visit[j]];
        return result;
    }

    void split(int start, int length, const std::vector<Range>& parent) {
        // Even counting every start on the shorter side cannot improve H_0.
        const int half = length/2;
        if (half < 2 || !(best[0].count < Count{2, half-1, half-1})) return;
        auto left = ranges(start, start+half);
        auto right = ranges(start+half, start+length);
        for (int j = 0; j < n; ++j) {
            auto [a, b] = parent[j];
            if (a < 0 || left[j].a != a || right[j].a != a) continue;
            const int loss = b-std::min(left[j].b, right[j].b);
            auto count = private_factors(words[j], start, length);
            if (best[loss].count < count)
                best[loss] = {count, start, length, j, a, b, left[j].b, right[j].b};
        }
        split(start, half, left);
        split(start+half, length-half, right);
    }

public:
    explicit Scan(int width) : n(width), words(n), best(n) {}

    void report(bool phrases) {
        lap();
        if (phrases) return pooled_phrases(words, period);
        split(0, period, ranges(0, period));
        // Only breakpoints of H_C, including H_0. Starts are one-based.
        Count high;
        for (int loss = 0; loss < n; ++loss) {
            const auto& v = best[loss];
            if (loss && !(high < v.count)) continue;
            high = v.count;
            std::cout << n << ' ' << period << ' ' << loss << ' ' << high.left
                      << ' ' << high.right << ' ' << high.k << ' ' << v.site
                      << ' ' << v.start+1 << ' ' << v.length << ' ' << v.a
                      << ' ' << v.b << ' ' << v.left << ' ' << v.right << std::endl;
        }
    }
};
} // namespace

int main(int argc, char** argv) {
    bool phrases = argc > 1 && std::string_view(argv[1]) == "--phrases";
    if (!phrases) std::cout << "n p C private_L private_R k site start length a b b_L b_R\n";
    for (int i = phrases ? 2 : 1; i < argc; ++i) {
        int n = std::stoi(argv[i]);
        if (n < 2 || n > 256) throw std::invalid_argument("use widths 2 to 256");
        Scan(n).report(phrases);
    }
}
