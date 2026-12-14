// One-pass census of repeated leaf intervals with periodic right strips.
// Compile with g++ -O3 -std=c++17 rank_gap_products.cpp -o /tmp/products.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using Tick = std::uint64_t;
using Row = std::string;  // A byte per position, widths 2 through 127.

static void sweep(Row& x) {
    for (size_t i = 1; i < x.size(); ++i) {
        const int gap = x[i] - x[i-1];
        if (gap == 1) --x[i];
        else if (!gap && (i+1 == x.size() || x[i+1] > x[i])) ++x[i];
    }
}

static Tick joint(Tick a, Tick b, Tick cap) {
    if (!a || !b) return 0;
    a /= std::gcd(a, b);
    return a <= cap/b ? a*b : 0;
}

// A return within the span is also a return of every independent piece.
// At an exact fit the initial free gaps are restored across the seam.
static Tick period(const Row& first, int a, int b, Tick cap) {
    if (!cap) return 0;
    if (b == a+1) return 1;
    const Row initial = first.substr(a, b-a);
    Row x = initial;
    for (Tick t = 1; t <= cap; ++t) {
        sweep(x);
        if (x == initial) return t;
    }
    return 0;
}

struct Vertex {
    Tick span, clock;
    Tick first;
    int width;
    std::vector<int> children;
};

struct Queue {
    Tick span = 0;
    Tick tick = 0;
    Row first;
    std::vector<int> children;
};

struct Graph {
    std::vector<Vertex> nodes;
    Tick ticks = 0;

    Graph(int n, Tick repeats, bool exterior) {
        std::unordered_map<Row, int> ids;
        std::vector<Queue> q(n);
        std::vector<Tick> last(n), before(n);
        Row row(n, 0), key;
        key.reserve(n+1);
        do {
            if (++ticks == 0) throw std::overflow_error("period exceeds 64 bits");
            sweep(row);
            for (int a = 1; a < n; ++a) {
                if (row[a]-row[a-1] <= 1) {
                    before[a] = last[a];
                    last[a] = ticks;
                }
            }
            // Larger cuts drain first, so arrivals cannot drain again.
            for (int a = n-1; a > 0; --a) {
                Queue& in = q[a];
                if (last[a] != ticks || (a != 1 && !in.span)) continue;
                int b = a+1;
                while (b < n && last[b] > before[a]) ++b;
                key.assign(row, 0, b);
                key.push_back(static_cast<char>(a));
                auto it = ids.find(key);
                int id;
                if (it == ids.end()) {
                    id = static_cast<int>(nodes.size());
                    ids.emplace(key, id);
                    const Tick span = a == 1 ? 1 : in.span;
                    const Tick clock = a == 1 ? 0 :
                        period(in.first, a, b, exterior ? span : span/repeats);
                    nodes.push_back({span, clock, a == 1 ? ticks : in.tick, b, {}});
                    if (clock || exterior) nodes.back().children = in.children;
                } else {
                    id = it->second;
                }
                if (b < n) {
                    Queue& out = q[b];
                    if (!out.span) {
                        out.first = a == 1 ? row : in.first;
                        out.tick = a == 1 ? ticks : in.tick;
                    }
                    out.children.push_back(id);
                    out.span += nodes[id].span;
                }
                in.children.clear();
                in.span = 0;
            }
        } while (row.back());
    }

    // Maximum number of distinct right-strip rows at a strict ancestor.
    // This pass needs full-span clocks and edges even at aperiodic vertices.
    std::vector<Tick> outside() const {
        std::vector<Tick> maximum(nodes.size());
        for (size_t i = nodes.size(); i-- > 0;) {
            const Vertex& v = nodes[i];
            Tick score = std::max(maximum[i], v.clock ? v.clock : v.span);
            for (int child : v.children)
                maximum[child] = std::max(maximum[child], score);
        }
        return maximum;
    }
};

struct Copy {
    Tick offset, clock;
};
using Copies = std::vector<Copy>;

struct Square {
    Tick length = 0, clock = 1;
    int a, b, c;
    Tick starts[4];
};

// Call visit for each aligned square, stopping if it returns true.
template<class Visit>
static bool align(const Copies& lower, const Copies& upper, Tick cap, Visit visit) {
    for (size_t j = 1; j < upper.size(); ++j) {
        for (size_t i = 0; i < j; ++i) {
            Tick q = joint(upper[i].clock, upper[j].clock, cap);
            if (!q) continue;
            for (size_t v = 1; v < lower.size(); ++v) {
                Tick r = joint(q, lower[v].clock, cap);
                if (!r) continue;
                for (size_t u = 0; u < v; ++u) {
                    if ((lower[v].offset - lower[u].offset) % q) continue;
                    Tick clock = joint(r, lower[u].clock, cap);
                    if (!clock) continue;
                    if (visit(clock, lower[u], lower[v], upper[i], upper[j])) return true;
                }
            }
        }
    }
    return false;
}

// Choose the top two pairs as a square. Both of their strips retain
// phase when changing the bottom choice iff its shift is 0 modulo q.
static bool cube(const Copies& low, const Copies& mid, const Copies& high, Tick cap) {
    return align(mid, high, cap, [&](Tick q, Copy, Copy, Copy, Copy) {
        for (size_t j = 1; j < low.size(); ++j) {
            Tick r = joint(q, low[j].clock, cap);
            if (!r) continue;
            for (size_t i = 0; i < j; ++i) {
                if ((low[j].offset-low[i].offset) % q == 0 &&
                    joint(r, low[i].clock, cap)) return true;
            }
        }
        return false;
    });
}

struct Census {
    const std::vector<Vertex>& nodes;
    Tick repeats;
    std::vector<Copies> paths;
    std::vector<int> touched;
    Tick pairs = 0, degree = 1, span = 0, laps = 0, squares = 0;
    Tick triples = 0, quadruples = 0, cubes = 0;
    Tick proper = 0, extended = 0;
    Tick proper_pairs = 0, extended_pairs = 0, inner_span = 0;
    Square best;

    // Traverse chronologically so offsets of each repeated type increase.
    void visit(int u, Tick start, Tick base) {
        Tick q = joint(base, nodes[u].clock, nodes[u].span/repeats);
        if (!q) return;
        for (int x : nodes[u].children) {
            if (q <= nodes[x].span/repeats) {
                if (paths[x].empty()) touched.push_back(x);
                paths[x].push_back({start, q});
                if (nodes[x].clock) visit(x, start, q);
            }
            start += nodes[x].span;
        }
    }

    Census(const Graph& graph, Tick threshold, bool check_cubes, bool exterior)
        : nodes(graph.nodes), repeats(threshold), paths(nodes.size()) {
        const auto outside = exterior ? graph.outside() : std::vector<Tick>();
        // IDs are topological. When visiting z, all lower pairs ending
        // at any descendant u have already been collected.
        std::unordered_map<int, std::vector<std::pair<int, Copies>>> below;
        for (size_t z = 0; z < nodes.size(); ++z) {
            if (!nodes[z].clock) continue;
            visit(z, 0, 1);
            for (int u : touched) {
                Copies& list = paths[u];
                if (list.size() >= 2) {
                    ++pairs;
                    degree = std::max<Tick>(degree, list.size());
                    span = std::max(span, nodes[u].span);
                    if (exterior && outside[z]) {
                        ++proper_pairs;
                        if (nodes[z].span <= outside[z]/nodes[z].span) {
                            ++extended_pairs;
                            inner_span = std::max(inner_span, nodes[u].span);
                        }
                    }
                    Tick first = nodes[u].span+1, second = first;
                    for (auto c : list) {
                        if (c.clock < first) {
                            second = first;
                            first = c.clock;
                        } else second = std::min(second, c.clock);
                    }
                    laps = std::max(laps, nodes[u].span/second);
                    auto pos = below.find(u);
                    if (pos != below.end()) {
                        for (const auto& pair : pos->second) {
                            ++triples;
                            auto next = below.find(pair.first);
                            if (next != below.end()) quadruples += next->second.size();
                            const Vertex& x = nodes[pair.first];
                            bool aligned = false;
                            align(pair.second, list, x.span/repeats,
                                [&](Tick clock, Copy a, Copy b, Copy c, Copy d) {
                                    aligned = true;
                                    if (__uint128_t(x.span)*best.clock >
                                        __uint128_t(best.length)*clock) {
                                        Tick first = nodes[z].first + c.offset;
                                        Tick second = nodes[z].first + d.offset;
                                        best = {x.span, clock, x.width, nodes[u].width, nodes[z].width,
                                                {first+a.offset, first+b.offset,
                                                 second+a.offset, second+b.offset}};
                                    }
                                    return false;
                                });
                            if (!aligned) continue;
                            ++squares;
                            if (exterior && outside[z]) {
                                ++proper;
                                extended += nodes[z].span <= outside[z]/nodes[z].span;
                            }
                            if (check_cubes && next != below.end()) {
                                for (const auto& low : next->second)
                                    cubes += cube(low.second, pair.second, list,
                                                  nodes[low.first].span/repeats);
                            }
                        }
                    }
                    below[z].emplace_back(u, std::move(list));
                }
                list.clear();
            }
            touched.clear();
        }
    }
};

int main(int argc, char** argv) {
    Tick repeats = 1;
    bool witness = false, check_cubes = false, exterior = false;
    std::vector<int> widths;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--witness") witness = true;
        else if (std::string(argv[i]) == "--cube") check_cubes = true;
        else if (std::string(argv[i]) == "--exterior") exterior = true;
        else if (std::string(argv[i]) == "--repeats" && i+1 < argc) {
            if (argv[i+1][0] == '-') return 1;
            repeats = std::stoull(argv[++i]);
        } else {
            const int n = std::stoi(argv[i]);
            if (n < 2 || n > 127) return 1;
            widths.push_back(n);
        }
    }
    if (!repeats || widths.empty()) return 1;
    std::cout << "n p pairs max_copies max_span max_laps squares";
    if (witness) std::cout << " triples quadruples";
    if (check_cubes) std::cout << " cubes";
    if (exterior) std::cout << " proper extended proper_pairs extended_pairs inner_span";
    if (witness) std::cout << " [length clock a b c start00 start10 start01 start11]";
    std::cout << '\n';
    for (int n : widths) {
        Graph graph(n, repeats, exterior);
        Census c(graph, repeats, check_cubes, exterior);
        std::cout << n << ' ' << graph.ticks << ' ' << c.pairs << ' ' << c.degree
                  << ' ' << c.span << ' ' << c.laps << ' ' << c.squares;
        if (witness) std::cout << ' ' << c.triples << ' ' << c.quadruples;
        if (check_cubes) std::cout << ' ' << c.cubes;
        if (exterior) std::cout << ' ' << c.proper << ' ' << c.extended << ' '
            << c.proper_pairs << ' ' << c.extended_pairs << ' ' << c.inner_span;
        if (witness) {
            const auto& w = c.best;
            if (w.length) {
                std::cout << ' ' << w.length << ' ' << w.clock
                          << ' ' << w.a << ' ' << w.b << ' ' << w.c;
                for (Tick t : w.starts) std::cout << ' ' << t;
            }
        }
        std::cout << std::endl;
    }
    return 0;
}
