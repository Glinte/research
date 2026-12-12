// Verify the length-13 overlap bound for particle pairs. C++17.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

using Word = std::uint32_t;
using Count = std::uint64_t;
constexpr int length = 13;
constexpr Word mask = (Word(1) << (2 * length - 2)) - 1;

struct Reachable {
    std::vector<Word> words;
    std::vector<std::vector<Word>> pred;
    std::unordered_map<Word, Word> index;

    Word add(Word w) {
        auto [it, fresh] = index.emplace(w, words.size());
        if (fresh) {
            words.push_back(w);
            pred.emplace_back();
        }
        return it->second;
    }

    // Chronological from the low bits, F=0, U=1, D=2, J=3.
    void visit(Word i, Word w, int b, int t, Word out) {
        for (; t < length; ++t) {
            Word c = w & 3;
            w >>= 2;
            if ((c == 2 && b < 0) || (c == 3 && b != -1)) return;
            b += (c == 1) - (c == 2);
            if (b < 0) {
                visit(i, w, 0, t + 1, out | (2u << (2 * t)));
                out |= 3u << (2 * t);
            } else if (b == 0) {
                out |= 1u << (2 * t);
                b = -1;
            }
        }
        auto k = add(out);
        if (pred[k].empty() || pred[k].back() != i) pred[k].push_back(i);
    }

    // Each id is an index into a subset of the 4^13 possible words.
    Reachable() {
        add(0);
        for (Word i = 0; i < words.size(); ++i)
            for (int b = -1; b <= length + 1; ++b) visit(i, words[i], b, 0, 0);
    }

    std::vector<Word> successful() const {
        std::vector<Word> queue;
        std::vector<bool> seen(words.size());
        auto enter = [&](Word i) {
            if (!seen[i]) {
                seen[i] = true;
                queue.push_back(i);
            }
        };
        for (Word j = 0; j < words.size(); ++j)
            if (!(words[j] & (words[j] >> 1) & 0x55555555u)) enter(j);
        for (Word i = 0; i < queue.size(); ++i)
            for (auto j : pred[queue[i]]) enter(j);
        return queue;
    }
};

int main() {
    const Reachable r;
    auto good = r.successful();
    std::unordered_map<Count, Word> sequence;
    std::vector<std::pair<Word, Word>> edges;
    auto id = [&](Word w, Word v) {
        if (sequence.size() >= std::numeric_limits<Word>::max())
            throw std::overflow_error("too many pairs");
        return sequence.emplace((Count(w) << 32) | v, sequence.size()).first->second;
    };
    for (auto j : good) {
        for (auto i : r.pred[j]) {
            Word w = r.words[i], v = r.words[j];
            Word start = id(w & mask, v & mask);
            Word end = id(w >> 2, v >> 2);
            edges.emplace_back(start, end);
        }
    }
    std::cout << r.words.size() << " reachable, " << good.size() << " successful, "
              << sequence.size() << " vertices, " << edges.size() << " edges\n";
    std::sort(edges.begin(), edges.end());
    std::vector<Count> v(sequence.size(), 1), next(sequence.size());
    const auto limit = std::numeric_limits<Count>::max();
    for (int step = 1; step <= 30; ++step) {
        std::fill(next.begin(), next.end(), 0);
        for (auto [i, j] : edges) {
            if (limit - next[i] < v[j]) throw std::overflow_error("path count");
            next[i] += v[j];
        }
        v.swap(next);
    }
    // v=M^30 1 and next=M^29 1.
    for (Word i = 0; i < v.size(); ++i) {
        if (limit/5 < v[i] || limit/12 < next[i]) throw std::overflow_error("ratio");
        if (5 * v[i] > 12 * next[i]) throw std::runtime_error("ratio exceeds 12/5");
    }
    std::cout << "5 M^30 1 <= 12 M^29 1, maximum count "
              << *std::max_element(v.begin(), v.end()) << '\n';
}
