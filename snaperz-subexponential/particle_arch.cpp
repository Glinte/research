// Build the contact-normalized rank transfer, then keep all successful
// vertices. Compile with g++ -O3 -std=c++17 particle_arch.cpp -o /tmp/arch
// See particle-arch.md for the two starting differences and rotation rule.
#include <charconv>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Index = std::uint32_t;
enum Letter : Word { F, U, D, J };

struct Transfer {
    int p;
    Word mask;
    std::vector<Word> words;
    std::vector<Index> offsets, edges, table;
    int height[33] = {};

    // Rotate only at down-steps into the minimum. The initial (all F)
    // profile is handled separately. Low bits are the earliest letters.
    Word representative(Word w, Word choices) const {
        Word best = choices & 1 ? w : UINT64_MAX;
        choices &= ~Word(1);
        while (choices) {
            int k = 2 * __builtin_ctzll(choices);
            choices &= choices - 1;
            Word v = (w >> k) | ((w << (2*p-k)) & mask);
            if (v < best) best = v;
        }
        return best;
    }

    // Open addressing, zero denotes an empty slot. Collisions always
    // compare full words. An edge is retained for each raw target phase.
    Index slot(Word w) const {
        Word h = w * 0x9e3779b97f4a7c15ull;
        h ^= h >> 29;
        Index i = Index(h) & (table.size()-1);
        while (table[i] && words[table[i]-1] != w)
            i = (i+1) & (table.size()-1);
        return i;
    }

    Index intern(Word w) {
        Index i = slot(w);
        if (table[i]) return table[i]-1;
        words.push_back(w);
        table[i] = Index(words.size());
        if (3*words.size() > 2*table.size()) {
            if (table.size() >= (1u << 30))
                throw std::length_error("vertex table full");
            table.assign(2*table.size(), 0);
            Index j = 0;
            for (Word v : words) table[slot(v)] = ++j;
        }
        return Index(words.size()-1);
    }

    // b is H(t)-K(t) for the old and proposed particle heights. Update
    // the left particle first, so d = H(t+1)-K(t). Only d=-1 branches.
    void extend(Word w, Word k, int t, int b, int initial, Word contacts) {
        for (; t<p; ++t, w>>=2) {
            Word letter = w & 3;
            if ((letter == D && b<0) || (letter == J && b!=-1)) return;
            int d = b + (letter == U) - (letter == D);
            if (d<0) {
                Word next = contacts;
                if (height[t+1] == 1) next |= Word(1) << ((t+1)%p);
                extend(w>>2, k | (D << (2*t)), t+1, 0, initial, next);
                k |= J << (2*t);
                b = -1;
            } else if (d == 0) {
                k |= U << (2*t);
                b = -1;
            } else {
                b = d;  // F
            }
        }
        if (b == initial && contacts) {
            if (edges.size() == UINT32_MAX)
                throw std::length_error("edge table full");
            edges.push_back(intern(representative(k, contacts)));
        }
    }

    explicit Transfer(int period)
        : p(period), mask(UINT64_MAX >> (64-2*p)), table(1024, 0) {
        intern(0);
        for (Index v = 0; v<words.size(); ++v) {
            offsets.push_back(Index(edges.size()));
            Word w = words[v];
            height[0] = 1;
            for (int t = 0; t<p; ++t) {
                Word c = (w >> (2*t)) & 3;
                height[t+1] = height[t] + (c == U) - (c == D);
            }
            extend(w, 0, 0, 0, 0, 0);
            extend(w, 0, 0, -1, -1, 0);
        }
        offsets.push_back(Index(edges.size()));
        std::vector<Index>().swap(table);
    }

    void report() const {
        Index n = Index(words.size());
        std::vector<Index> start(n+1), reverse(edges.size());
        for (Index j : edges) ++start[j];
        for (Index i = 1; i<=n; ++i) start[i] += start[i-1];
        for (Index i = 0; i<n; ++i)
            for (Index t = offsets[i]; t<offsets[i+1]; ++t)
                reverse[--start[edges[t]]] = i;

        std::vector<Index> useful;
        std::vector<bool> seen(n);
        for (Index i = 0; i<n; ++i) {
            // J (11) forces a join and cannot end a word.
            if (!(words[i] & (words[i]>>1) & 0x5555555555555555ull)) {
                useful.push_back(i);
                seen[i] = true;
            }
        }
        for (Index t = 0; t<useful.size(); ++t) {
            Index i = useful[t];
            for (Index k = start[i]; k<start[i+1]; ++k) {
                Index j = reverse[k];
                if (!seen[j]) {
                    seen[j] = true;
                    useful.push_back(j);
                }
            }
        }
        std::cout << p << " " << n << " " << edges.size() << " "
                  << useful.size() << "\n";
        // Only the useful words are needed to reconstruct the small graph.
        for (Index i : useful) {
            Word w = words[i];
            for (int t = 0; t<p; ++t, w>>=2) std::cout << "FUDJ"[w&3];
            std::cout << "\n";
        }
    }
};

int main(int argc, char **argv) {
    try {
        for (int i = 1; i<argc; ++i) {
            std::string arg(argv[i]);
            int p = 0;
            auto end = arg.data() + arg.size();
            auto r = std::from_chars(arg.data(), end, p);
            if (r.ec != std::errc() || r.ptr != end || p<1 || p>32)
                throw std::invalid_argument("expected periods in 1..32");
            Transfer(p).report();
        }
        if (argc == 1) throw std::invalid_argument("supply one or more periods");
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
