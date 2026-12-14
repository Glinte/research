// Compute the languages of columns with a prescribed gap between saturations.
// The cost is in the gap, independently of the circumference. See height-window.md.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

using std::vector;

namespace {
using Index = uint32_t;
constexpr Index none = std::numeric_limits<Index>::max();

Index checked(uint64_t a) {
    if (a >= none) throw std::overflow_error("too many vertices or edges");
    return static_cast<Index>(a);
}

// A path reads the heights of the successive vertices. Rows are sorted sets.
struct Graph {
    vector<Index> h;
    vector<Index> row{0};
    vector<Index> to;

    Index size() const { return checked(h.size()); }
    void push(Index height) {
        h.push_back(height);
        row.push_back(checked(to.size()));
    }
    void finish(Index height) {
        auto lo = to.begin() + row.back();
        std::sort(lo, to.end());
        to.erase(std::unique(lo, to.end()), to.end());
        push(height);
    }
    Graph reverse() const {
        Graph b;
        b.h = h;
        b.row.resize(h.size()+1);
        for (Index v : to) ++b.row[v+1];
        for (Index i = 0; i < size(); ++i) b.row[i+1] += b.row[i];
        b.to.resize(to.size());
        auto cursor = b.row;
        for (Index i = 0; i < size(); ++i) {
            for (Index j = row[i]; j < row[i+1]; ++j) {
                b.to[cursor[to[j]]++] = i;
            }
        }
        return b;
    }

    // Delete vertices that cannot have an infinite past, to a fixed point.
    Graph sources() const {
        vector<Index> deg(h.size());
        for (Index v : to) ++deg[v];
        vector<Index> q;
        for (Index i = 0; i < size(); ++i) {
            if (!deg[i]) q.push_back(i);
        }
        for (size_t t = 0; t < q.size(); ++t) {
            Index i = q[t];
            for (Index j = row[i]; j < row[i+1]; ++j) {
                if (!--deg[to[j]]) q.push_back(to[j]);
            }
        }
        Index n = 0;
        for (auto &v : deg) v = v ? n++ : none;
        Graph b;
        b.h.reserve(n);
        b.row.reserve(n+1);
        for (Index i = 0; i < size(); ++i) if (deg[i] != none) {
            for (Index j = row[i]; j < row[i+1]; ++j) b.to.push_back(deg[to[j]]);
            b.push(h[i]);
        }
        return b;
    }

    bool same(Index i, Index v) const {
        return h[i] == h[v] && row[i+1]-row[i] == row[v+1]-row[v] &&
               std::equal(to.begin()+row[i], to.begin()+row[i+1], to.begin()+row[v]);
    }
    uint64_t hash(Index i) const {
        uint64_t a = h[i]+1;
        for (Index j = row[i]; j < row[i+1]; ++j) {
            a = (a ^ (a >> 31))*UINT64_C(0x9e3779b97f4a7c15)+to[j];
        }
        a = (a ^ (a >> 31))*UINT64_C(0xbf58476d1ce4e5b9);
        return a ^ (a >> 33);
    }
    // Merge equal heights with identical successor sets. Hash matches alone
    // are insufficient here, so check the ordered neighbor lists literally.
    Graph merge() && {
        size_t m = 1;
        while (m < h.size()*3/2+1) m *= 2;
        vector<Index> slot(m, none), group(h.size()), first;
        for (Index i = 0; i < size(); ++i) {
            size_t j = hash(i) & (m-1);
            while (slot[j] != none && !same(i, slot[j])) j = (j+1) & (m-1);
            if (slot[j] == none) {
                slot[j] = i;
                group[i] = checked(first.size());
                first.push_back(i);
            } else {
                group[i] = group[slot[j]];
            }
        }
        if (first.size() == h.size()) return std::move(*this);
        Graph b;
        b.h.reserve(first.size());
        b.row.reserve(first.size()+1);
        b.to.reserve(to.size());
        for (Index i : first) {
            for (Index j = row[i]; j < row[i+1]; ++j) b.to.push_back(group[to[j]]);
            b.finish(h[i]);
        }
        return b;
    }
};

Graph reduce(Graph a, bool trim_both = true) {
    a = a.sources();
    if (trim_both) a = a.reverse().sources().reverse();
    for (;;) {
        Index n = a.size();
        a = std::move(a).merge().reverse().merge().reverse();
        if (n == a.size()) return a;
    }
}

Graph lift(const Graph& a) {
    // b_s is a vertex of a. Attach a candidate 0 <= c_s <= b_s+1.
    vector<Index> off{0};
    off.reserve(a.h.size()+1);
    for (Index b : a.h) off.push_back(checked(uint64_t(off.back())+b+2));
    Graph x;
    x.h.reserve(off.back());
    x.row.reserve(off.back()+1);
    for (Index i = 0; i < a.size(); ++i) {
        Index b = a.h[i];
        for (Index c = 0; c <= b+1; ++c) {
            for (Index j = a.row[i]; j < a.row[i+1]; ++j) {
                Index v = a.to[j];
                Index next = a.h[v] < b ? std::min(c, b) : b+1-(c == b+1);
                x.to.push_back(off[v]+next);
            }
            x.push(c);
        }
    }
    // Every vertex has at least one successor and this remains true after
    // deleting sources and merging, so there is no need to trim sinks.
    return reduce(std::move(x), false);
}

Graph saturated(const Graph& a) {
    Graph x;
    for (Index i = 0; i < a.size(); ++i) {
        for (Index j = a.row[i]; j < a.row[i+1]; ++j) {
            Index v = a.to[j];
            if (!a.h[i] || a.h[i] == a.h[v]+1) x.to.push_back(v);
        }
        x.push(a.h[i]);
    }
    return reduce(std::move(x));
}

Graph back(const Graph& a, Index cap) {
    // Attach predecessor heights in right-to-left traversal order.
    Graph r = a.reverse(), x;
    checked(uint64_t(r.size())*(cap+1));
    for (Index i = 0; i < r.size(); ++i) {
        Index z = r.h[i];
        for (Index c = 0; c <= cap; ++c) {
            for (Index j = r.row[i]; j < r.row[i+1]; ++j) {
                Index v = r.to[j];
                Index b = r.h[v] == z ? c+1 : z-(r.h[v] < z);
                if (b <= cap) x.to.push_back(v*(cap+1)+b);
            }
            x.push(c);
        }
    }
    return reduce(std::move(x)).reverse();
}

void write(Index g, Index n1, Index e1, Index n2, Index e2, const Graph& b) {
    std::printf("%u %u %u %u %u %u %u\n", g, n1, e1, n2, e2,
                b.size(), checked(b.to.size()));
    for (Index i = 0; i < b.size(); ++i) {
        std::printf("%u", b.h[i]);
        for (Index j = b.row[i]; j < b.row[i+1]; ++j) std::printf(" %u", b.to[j]);
        std::printf("\n");
    }
    std::fflush(stdout);
}

void run(int limit) {
    Graph a{{1, 0, 2}, {0, 2, 3, 4}, {1, 2, 0, 0}};
    for (int g = 1; g <= limit; ++g) {
        Graph b = saturated(a);
        Index n = b.size(), edges = checked(b.to.size());
        for (int i = 2*g-3; i >= 0; --i) b = back(b, i+2);
        write(g, a.size(), checked(a.to.size()), n, edges, b);
        if (g < limit) {
            a = lift(a);
            a = lift(a);
        }
    }
}

// Descend from an arbitrary saturation. Heights touching a nonflat
// edge are known. Across a flat edge the preceding height increases
// by one, so propagating the possible heights to a fixed point suffices.
Graph reversed_predecessors(const Graph& a, Index cap) {
    using Mask = uint64_t;
    if (cap >= 63) throw std::overflow_error("too many heights");
    const Mask allowed = (Mask(1) << (cap+1))-1;
    vector<Mask> possible(a.size());
    for (Index i = 0; i < a.size(); ++i) {
        for (Index j = a.row[i]; j < a.row[i+1]; ++j) {
            Index z = a.h[a.to[j]];
            if (a.h[i] == z) continue;
            Index b = z - (a.h[i] < z);
            if (b <= cap) possible[i] |= Mask(1) << b;
        }
    }
    bool changed = true;
    while (changed) {
        changed = false;
        for (Index i = 0; i < a.size(); ++i) {
            Mask m = possible[i];
            for (Index j = a.row[i]; j < a.row[i+1]; ++j) {
                Index v = a.to[j];
                if (a.h[i] == a.h[v]) m |= (possible[v] << 1) & allowed;
            }
            if (m != possible[i]) {
                possible[i] = m;
                changed = true;
            }
        }
    }
    vector<Index> off(a.h.size()+1);
    for (Index i = 0; i < a.size(); ++i)
        off[i+1] = checked(uint64_t(off[i])+__builtin_popcountll(possible[i]));

    Graph x;
    x.h.reserve(off.back());
    x.row.reserve(off.back()+1);
    Graph r = a.reverse();
    for (Index i = 0; i < r.size(); ++i) {
        Index z = r.h[i];
        for (Mask m = possible[i]; m; m &= m-1) {
            Index c = __builtin_ctzll(m);
            for (Index j = r.row[i]; j < r.row[i+1]; ++j) {
                Index v = r.to[j];
                Index b = r.h[v] == z ? c+1 : z-(r.h[v] < z);
                if (b <= cap) {
                    Mask below = possible[v] & ((Mask(1) << b)-1);
                    x.to.push_back(off[v]+__builtin_popcountll(below));
                }
            }
            x.push(c);
        }
    }
    return x;
}

// The first 46 levels use heights below 32. Twelve height labels
// fit in one integer, with exact comparisons in the hash table.
constexpr Index window_length = 12, window_limit = 46;
using Windows = std::unordered_set<uint64_t>;

void collect(const Graph& a, Index i, Index left, uint64_t word, Windows& out) {
    word = 32*word+a.h[i];
    if (left == 1) {
        out.insert(word);
        return;
    }
    for (Index j = a.row[i]; j < a.row[i+1]; ++j)
        collect(a, a.to[j], left-1, word, out);
}

bool matches(const Graph& b, Index i, Index left, uint64_t word, const Windows& set) {
    word = 32*word+b.h[i];
    if (left == 1) return set.count(word);
    for (Index j = b.row[i]; j < b.row[i+1]; ++j)
        if (matches(b, b.to[j], left-1, word, set)) return true;
    return false;
}

vector<Windows> windows(Index limit) {
    Graph a{{1, 0, 2}, {0, 2, 3, 4}, {1, 2, 0, 0}};
    vector<Windows> out(limit+1);
    for (Index z = 2; z <= limit; z += 2) {
        for (Index i = 0; i < a.size(); ++i)
            collect(a, i, window_length, 0, out[z]);
        if (z < limit) a = lift(lift(a));
    }
    return out;
}

Graph filter(const Graph& b, const Windows& set) {
    Graph x;
    for (Index i = 0; i < b.size(); ++i) {
        for (Index j = b.row[i]; j < b.row[i+1]; ++j) {
            if (matches(b, b.to[j], window_length-1, b.h[i], set))
                x.to.push_back(b.to[j]);
        }
        x.push(b.h[i]);
    }
    return reduce(std::move(x));
}

void descend(Index first, Index last) {
    auto allowed = windows(std::min(window_limit, 2*last-2));
    for (Index g = first; g <= last; ++g) {
        Graph b;
        for (Index height = 0; height <= g+(g%2 == 0); ++height) {
            if (height) b.to.push_back(height-1);
            else for (Index j = 1; j <= g+1; j += 2) b.to.push_back(j);
            b.push(height);
        }
        Index n = b.size(), edges = checked(b.to.size());
        Index peak = n, peak_edges = edges;
        for (Index z = 2*g-1; z >= 2; --z) {
            b = reduce(reversed_predecessors(b, z/2+1)).reverse();
            peak = std::max(peak, b.size());
            peak_edges = std::max(peak_edges, checked(b.to.size()));
            if (z < allowed.size() && z%2 == 0) b = filter(b, allowed[z]);
        }
        write(g, n, edges, peak, peak_edges, b);
    }
}
} // namespace

int main(int argc, char **argv) {
    if (argc == 4 && std::string(argv[1]) == "--down") {
        int first = std::atoi(argv[2]), last = std::atoi(argv[3]);
        if (1 <= first && first <= last && last <= 60) {
            descend(first, last);
            return 0;
        }
    }
    int limit = argc == 2 ? std::atoi(argv[1]) : 0;
    if (limit < 1 || limit > 100) {
        std::fprintf(stderr, "usage: height_window GAP_LIMIT_IN_PAIRS (1..100)\n");
        std::fprintf(stderr, "       height_window --down FIRST LAST (1..60)\n");
        return 2;
    }
    run(limit);
}
