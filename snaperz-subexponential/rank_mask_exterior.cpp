// g++ -O3 -std=c++17 rank_mask_exterior.cpp -o /tmp/exterior
// /tmp/exterior [--prefix] n m -> n m lap exponent start length period
// /tmp/exterior --head n -> n 1 lap exponent start length period
// /tmp/exterior --sample n -> n edge sections symbols distinct k (one line per edge)
// The head mode uses the section letters in rank-mask-head.md.
// Read the first and last m piles jointly, or just the first m with --prefix.
// Times run forward in inverse ticks, beginning at the packed root.
// The witness is [start,start+length), with no wrap at the end of the lap.
#include <charconv>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>

#include "local_history_measure.h"

using snaperz::complexity::List;
using snaperz::complexity::suffix_array;

constexpr int max_length = std::numeric_limits<int>::max()-3;

template<class Cell>
static void advance_inverse(std::vector<Cell>& row) {
    for (int j = int(row.size())-2; j >= 0; --j) {
        if (!row[j]) continue;
        if (row[j+1]) {
            ++row[j];
            --row[j+1];
        } else {
            row[j+1] = row[j]-1;
            row[j] = 1;
        }
    }
}

// Each symbol is the exact tuple, including pile sizes. A hash collision
// cannot merge tuples. Release the dictionary before indexing the lap.
template<class Cell>
static int exterior(int n, int m, bool prefix, List& word) {
    std::vector<Cell> row(n);
    row[0] = static_cast<Cell>(n);
    int lap = 0;
    // At most one missing site implies that the total mass recovers the
    // full row. In this case and for empty observations only count ticks.
    const bool record = m > 0 && m < (prefix ? n-1 : n/2);
    std::unordered_map<std::string, int> names;
    const size_t bytes = record ? sizeof(Cell)*m : 0;
    std::string key(prefix ? bytes : 2*bytes, '\0');
    do {
        if (lap >= max_length)
            throw std::length_error("lap too long for suffix array");
        ++lap;
        if (record) {
            std::memcpy(key.data(), row.data(), bytes);
            if (!prefix) std::memcpy(key.data()+bytes, row.data()+n-m, bytes);
            word.push_back(names.try_emplace(key, int(names.size())+1).first->second);
        }
        advance_inverse(row);
    } while (row[0] != n);
    if (names.size() == size_t(lap)) word.clear();
    if (!word.empty()) word.push_back(0);  // unique sentinel
    return lap;
}

// Kasai LCP array. Group the minima into small blocks so the tree adds
// only two integers per block. Each exact extension costs O(log lap).
class Suffixes {
    static constexpr int block = 16;
    int count;
    List lcp, tree;

public:
    List rank;

    explicit Suffixes(const List& word) {
        int n = int(word.size())-1;
        auto sa = suffix_array(word, 1+*std::max_element(word.begin(), word.end()));
        rank.resize(n);
        for (int r = 1; r <= n; ++r) rank[sa[r]] = r-1;
        lcp.resize(n);
        int h = 0;
        for (int i = 0; i < n; ++i) {
            int j = sa[rank[i]];  // predecessor, including the sentinel
            while (word[i+h] == word[j+h]) ++h;
            lcp[rank[i]] = h;
            if (h) --h;
        }
        count = n/block;
        tree.resize(2*count);
        for (int i = 0; i < count; ++i) {
            auto begin = lcp.begin()+block*i;
            tree[count+i] = *std::min_element(begin, begin+block);
        }
        for (int i = count-1; i > 0; --i)
            tree[i] = std::min(tree[2*i], tree[2*i+1]);
    }

    // Distinct nonempty suffixes.
    int common(int i, int j) const {
        int a = rank[i], b = rank[j];
        if (a > b) std::swap(a, b);
        ++a;
        ++b;
        int best = int(rank.size());
        while (a < b && a%block) best = std::min(best, lcp[a++]);
        while (a < b && b%block) best = std::min(best, lcp[--b]);
        for (a = a/block+count, b = b/block+count; a < b; a /= 2, b /= 2) {
            if (a%2) best = std::min(best, tree[a++]);
            if (b%2) best = std::min(best, tree[--b]);
        }
        return best;
    }

    // The final section is uniquely longest, hence has a unique symbol.
    // Every wrapping k-word contains that symbol in a different position.
    // Its k-1 contributions exactly cancel the short suffixes in the LCP
    // histogram of the linear word.
    std::pair<int,int> section_peak() const {
        int n = int(rank.size());
        List histogram(n);
        for (int h : lcp) ++histogram[h];
        int distinct = 0, best = 0, k = 1;
        for (int d = 1; d <= n; ++d) {
            distinct += histogram[d-1];
            if (distinct*1LL*k > best*1LL*d) {
                best = distinct;
                k = d;
            }
        }
        return {best,k};
    }
};

struct Witness {
    int exponent = 1, start = 0, length = 1, period = 1;

    void consider(int a, int len, int p) {
        int e = len/p;
        if (e > exponent || (e == exponent && (p < period ||
            (p == period && a < start))))
            *this = {e, a, len, p};
    }
};

// All maximal runs are covered by nearest smaller and nearest larger
// suffixes. For a run [l,r) of least period p, choose the order in which
// suffix r is below r-p. The first p starts include the least rotation
// of the primitive p-block. At this i, suffix i+p is below i. Every
// intermediate suffix is above i: a Lyndon word is strictly below each
// proper nonempty suffix already at a differing letter. Thus i+p is the
// nearest such suffix. Reversing the suffix ranks handles the other order.
// Time O(lap log lap), space O(lap), after interning the exterior tuples.
static Witness measure(List& word, bool allow_larger_end = false) {
    int n = int(word.size())-1;
    Suffixes forward(word);
    std::reverse(word.begin(), word.end()-1);
    Suffixes backward(word);
    std::reverse(word.begin(), word.end()-1);
    Witness best;
    List stack(n);
    for (bool smaller : {false, true}) {
        int top = 0;
        for (int i = n-1; i >= 0; --i) {
            while (top && ((forward.rank[stack[top-1]] < forward.rank[i]) != smaller))
                --top;
            int j = top ? stack[top-1] : n;
            stack[top++] = i;
            int p = j-i;
            if (j == n || p > n/std::max(best.exponent, 2) || word[i] != word[j])
                continue;
            int left = 0;
            if (i && word[i-1] == word[j-1]) {
                if (p == 1) continue;
                left = backward.common(n-i, n-j);
                if (left >= p) continue;  // keep only roots in the first block
            }
            int right = forward.common(i, j);
            if (left+right < p) continue;
            // A relaxed power of exponent >= 5 still has >= 4 complete
            // ordinary copies. Try one additional letter at a maximal run.
            int end = j+right;
            int extra = allow_larger_end && end < n && word[end] > word[end-p];
            best.consider(i-left, left+p+right+extra, p);
        }
    }
    return best;
}

// Only retain section excesses, plus one so that zero is the sentinel.
// The final ramp ends one tick short because the return is excluded.
static void report_head(int n) {
    List row(n), word;
    row[0] = n;
    std::int64_t lap = 0;
    do {
        advance_inverse(row);
        ++lap;
        if (row[0] >= 17 && !row[1]) {
            if (word.size() >= max_length)
                throw std::length_error("too many sections for suffix array");
            word.push_back(row[0]-15);
        }
    } while (row[0] != n);
    --word.back();
    word.push_back(0);
    auto best = measure(word, true);
    int exponent = 4;
    std::int64_t start = 1, period = 32;
    if (best.exponent > exponent) {
        exponent = best.exponent;
        for (int i = 0; i < best.start; ++i) start += 465LL+word[i];
        period = 0;
        for (int i = 0; i < best.period; ++i) period += 465LL+word[best.start+i];
    }
    std::cout << n << " 1 " << lap << ' ' << exponent << ' ' << start << ' '
              << period*exponent << ' ' << period << '\n';
}

struct Sample {
    int edge;
    std::string bits;
    std::unordered_map<std::string,int> names;
    List letters;

    explicit Sample(int i) : edge(i) {}

    void append(std::int64_t tick, bool hit) {
        if (!(tick%8)) bits.push_back(0);
        if (hit) bits.back() |= 1U << (tick%8);
    }

    void finish(std::int64_t length) {
        append(length, true);  // preserve the length, including trailing zeros
        if (letters.size() >= max_length)
            throw std::length_error("too many sections for suffix array");
        letters.push_back(names.try_emplace(bits, int(names.size())+1).first->second);
        bits.clear();
    }
};

static void report_samples(int n) {
    List row(n);
    row[0] = n;
    int step = 1;
    while (step*1LL*step < n) ++step;
    std::vector<Sample> samples;
    for (std::int64_t i = step; i < n; i += step) samples.emplace_back(int(i));
    std::int64_t tick = 0;
    do {
        advance_inverse(row);
        for (auto& sample : samples)
            sample.append(tick, row[sample.edge-1] && row[sample.edge]);
        ++tick;
        if (row[0] >= 17 && !row[1]) {
            for (auto& sample : samples) sample.finish(tick);
            tick = 0;
        }
    } while (row[0] != n);
    for (auto& sample : samples) {
        auto size = sample.letters.size();
        auto alphabet = sample.names.size();
        sample.names.clear();
        sample.letters.push_back(0);
        auto [distinct,k] = Suffixes(sample.letters).section_peak();
        std::cout << n << ' ' << sample.edge << ' ' << size << ' '
                  << alphabet << ' ' << distinct << ' ' << k << '\n';
    }
}

static int integer(std::string_view x) {
    int value;
    auto end = x.data()+x.size();
    auto result = std::from_chars(x.data(), end, value);
    return result.ec == std::errc{} && result.ptr == end ? value : -1;
}

int main(int argc, char** argv) {
    bool head = argc == 3 && std::string_view(argv[1]) == "--head";
    bool sample = argc == 3 && std::string_view(argv[1]) == "--sample";
    bool sections = head || sample;
    bool prefix = argc > 1 && std::string_view(argv[1]) == "--prefix";
    int first = prefix ? 2 : 1;
    int n = sections ? integer(argv[2]) : argc == first+2 ? integer(argv[first]) : -1;
    int m = sections ? 1 : argc == first+2 ? integer(argv[first+1]) : -1;
    if (n < (sections ? 17 : 1) || m < 0 || m > n || n > max_length) {
        std::cerr << "usage: rank-mask-exterior [--prefix] n m   (n >= 1, 0 <= m <= n)\n"
                     "       rank-mask-exterior --head n         (n >= 17)\n"
                     "       rank-mask-exterior --sample n       (n >= 17)\n";
        return 2;
    }
    try {
        if (sample) {
            report_samples(n);
            return 0;
        }
        if (head) {
            report_head(n);
            return 0;
        }
        List word;
        int lap = n <= 255 ? exterior<unsigned char>(n, m, prefix, word)
                           : exterior<int>(n, m, prefix, word);
        Witness best;
        if (!m) best = {lap, 0, lap, 1};
        else if (!word.empty()) best = measure(word);
        std::cout << n << ' ' << m << ' ' << lap << ' ' << best.exponent << ' '
                  << best.start << ' ' << best.length << ' ' << best.period << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
