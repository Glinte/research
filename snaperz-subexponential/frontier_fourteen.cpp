// Finite certificate for fourteen-tick signals across physical prefixes.
// Compile with c++ -std=c++17 -O2 frontier_fourteen.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

constexpr int period = 14;
const string pulse = "--0.....2.....";
const string zero(period, '.');
using Row = array<int, 12>;

struct Edge {
    int from, to;
    unsigned short contact;
    unsigned char input, output;
};

struct Graph {
    int size;
    vector<Edge> edges;
};

// Find strongly connected components by two searches, reversing every
// edge for the second one. A component must support an input one,
// an output one, and contact at every retained site.
vector<Graph> live(const Graph &g, int need) {
    int n = g.size;
    vector<int> head(n), next(g.edges.size()), seen(n), order, stack;
    auto build = [&](bool reverse) {
        fill(head.begin(), head.end(), -1);
        for (int i = 0; i < (int)g.edges.size(); ++i) {
            Edge e = g.edges[i];
            int x = reverse ? e.to : e.from;
            next[i] = head[x];
            head[x] = i;
        }
    };
    build(false);
    for (int x = 0; x < n; ++x) {
        if (seen[x]) continue;
        seen[x] = 1;
        stack.push_back(x);
        while (!stack.empty()) {
            int y = stack.back();
            int i = head[y];
            if (i < 0) {
                order.push_back(y);
                stack.pop_back();
                continue;
            }
            head[y] = next[i];
            int z = g.edges[i].to;
            if (!seen[z]) {
                seen[z] = 1;
                stack.push_back(z);
            }
        }
    }
    build(true);
    int parts = 0;
    for (int j = n-1; j >= 0; --j) {
        int x = order[j];
        if (seen[x] != 1) continue;
        ++parts;
        stack.push_back(x);
        seen[x] = -parts;
        while (!stack.empty()) {
            int y = stack.back();
            stack.pop_back();
            for (int i = head[y]; i >= 0; i = next[i]) {
                int z = g.edges[i].from;
                if (seen[z] == 1) {
                    seen[z] = -parts;
                    stack.push_back(z);
                }
            }
        }
    }
    vector<int> flags(parts+1), index(parts+1, -1), label(n);
    for (Edge e : g.edges) {
        if (seen[e.from] == seen[e.to]) {
            flags[-seen[e.from]] |= e.contact | (e.input<<14) | (e.output<<15);
        }
    }
    need |= 3<<14;
    vector<Graph> out;
    for (int i = 1; i <= parts; ++i) {
        if ((flags[i] & need) != need) continue;
        index[i] = out.size();
        out.push_back({0, {}});
    }
    for (int x = 0; x < n; ++x) {
        int i = index[-seen[x]];
        if (i >= 0) label[x] = out[i].size++;
    }
    for (Edge e : g.edges) {
        int i = index[-seen[e.from]];
        if (i < 0 || seen[e.from] != seen[e.to]) continue;
        e.from = label[e.from];
        e.to = label[e.to];
        out[i].edges.push_back(e);
    }
    return out;
}

// Enumerate Catalan rows. Four bits suffice per occupancy.
uint64_t code(const Row &x) {
    uint64_t k = 0;
    for (int a : x) k = 16*k+a;
    return k;
}

void generate(vector<Row> &rows, Row x, int n, int i, int left) {
    if (i == n) {
        assert(left == 0);
        rows.push_back(x);
        return;
    }
    for (int a = max(0, left-(n-i-1)); a <= left; ++a) {
        x[i] = a;
        generate(rows, x, n, i+1, left-a);
    }
}

struct Slot {
    Edge edge;
    string signal;
};

vector<Slot> slots(int k, int &size) {
    int n = k+2;
    vector<Row> rows;
    generate(rows, {}, n, 0, n);
    size = rows.size();
    unordered_map<uint64_t, int> rank;
    for (int i = 0; i < size; ++i) rank.emplace(code(rows[i]), i);
    vector<Slot> out;
    for (int i = 0; i < size; ++i) {
        for (unsigned char bit : {0, 1}) {
            Row x = rows[i];
            unsigned short mask = 0;
            string signal;
            for (char a : bit ? pulse : zero) {
                if (a != '.' && (a == '-') != bool(x[0])) break;
                int h = 0;
                for (int j = n-1; j > 0; --j) {
                    h += 1-x[j];
                    if (!h && j <= k) mask |= 1<<(j-1);
                }
                signal += !x[k-1] ? '.' : x[k] ? '-' : '0'+x[k-1]-1;
                for (int j = n-2; j >= 0; --j) {
                    if (!x[j]) continue;
                    if (x[j+1]) {
                        ++x[j];
                        --x[j+1];
                    } else {
                        x[j+1] = x[j]-1;
                        x[j] = 1;
                    }
                }
                if (a == '-') --x[0];
                if (a == '2') x[0] += 2;
            }
            if (signal.size() != period) continue;
            int dest = rank.at(code(x));
            out.push_back({{i, dest, mask, bit, 0}, signal});
        }
    }
    return out;
}

// Split the output across the seam between two consecutive packets.
Graph align(int n, const vector<Slot> &tape, int lag) {
    Graph g{2*n, {}};
    for (int old : {0, 1}) {
        for (int bit : {0, 1}) {
            string signal = (old ? pulse : zero).substr(period-lag)
                          + (bit ? pulse : zero).substr(0, period-lag);
            for (const Slot &s : tape) {
                if (s.signal != signal) continue;
                Edge e = s.edge;
                e.from = 2*e.from+old;
                e.to = 2*e.to+bit;
                e.output = bit;
                g.edges.push_back(e);
            }
        }
    }
    return g;
}

bool contains(const Graph &g, const string &word) {
    vector<char> here(g.size, 1), there(g.size);
    for (char b : word) {
        fill(there.begin(), there.end(), 0);
        for (Edge e : g.edges) {
            if (here[e.from] && e.output == b-'0') there[e.to] = 1;
        }
        here.swap(there);
    }
    return count(here.begin(), here.end(), 1);
}

// Compose the output bits of f with the input bits of g. Contact
// requirements are kept for the last column only. Starting at bit ten
// also record a one on each wire, including all earlier joins.
Graph compose(const Graph &f, const Graph &g) {
    Graph out{f.size*g.size, {}};
    for (Edge a : f.edges) {
        for (Edge b : g.edges) {
            if (a.output != b.input) continue;
            out.edges.push_back({a.from*g.size+b.from, a.to*g.size+b.to,
                                 static_cast<unsigned short>(b.contact | ((a.contact & ~1023)<<1)
                                                                    | (a.output<<10)),
                                 a.input, b.output});
        }
    }
    return out;
}

// Accept cyclic words with zero runs of length five or >=15, or
// with isolated ones and gaps of one or >=15 avoiding 10101.
Graph gaps(bool sparse) {
    Graph g{sparse ? 18 : 16, {}};
    for (int i = 0; i <= 15; ++i) {
        g.edges.push_back({i, min(i+1,15), 0, 0, 0});
    }
    g.edges.push_back({15, 0, 0, 1, 1});
    if (sparse) {
        g.edges.push_back({1, 16, 0, 1, 1});
        g.edges.push_back({16, 17, 0, 0, 0});
        g.edges.push_back({17, 2, 0, 0, 0});
    } else {
        g.edges.push_back({5, 0, 0, 1, 1});
        g.edges.push_back({0, 0, 0, 1, 1});
    }
    return g;
}

int main() {
    Graph alpha{}, beta{};
    vector<Graph> gamma;
    const int full = 1023;
    for (int k = 1; k <= 10; ++k) {
        int n;
        auto tape = slots(k, n);
        for (int h = 0; h < period; ++h) {
            auto components = live(align(n, tape, h), (1<<k)-1);
            if (k < 10) assert(components.empty());
            if (k == 10) assert(components.size() == (h == 12 ? 2 : 1));
            for (const Graph &g : components) {
                cout << "k=" << k << " lag=" << h << " states=" << g.size
                     << " edges=" << g.edges.size() << endl;
                Graph all{g.size, {}};
                for (Edge e : g.edges) if (e.output) all.edges.push_back(e);
                assert(live(all, full).empty());
                if (h == 12 && g.size == 7) {
                    assert(g.edges.size() == 10);
                    beta = g;
                    continue;
                }
                for (int z = 1; z < 15; ++z) {
                    if (z == (h == 12 ? 5 : 1)) continue;
                    assert(!contains(g, "1"+string(z, '0')+"1"));
                }
                if (h == 12) {
                    alpha = g;
                } else {
                    assert(!contains(g, "11"));
                    assert(!contains(g, "10101"));
                    gamma.push_back(g);
                }
            }
        }
    }
    assert(alpha.size && beta.size);
    assert(live(compose(gaps(false), alpha), 2047).empty());
    Graph twice = compose(beta, beta);
    assert(live(compose(twice, beta), 4095).empty());
    assert(live(compose(twice, alpha), 4095).empty());
    for (auto &g : gamma) assert(live(compose(twice, g), 4095).empty());
    for (auto &g : live(compose(beta, alpha), 2047)) {
        assert(!contains(g, "11"));
    }
    auto isolated = gaps(false);
    isolated.edges.pop_back();
    auto sparse = gaps(true);
    for (auto &g : gamma) assert(live(compose(sparse, g), 2047).empty());
    assert(live(compose(sparse, alpha), 2047).empty());
    for (const auto &input : {isolated, sparse}) {
        for (const auto &current : live(compose(input, beta), 2047)) {
            cout << "after beta states=" << current.size
                 << " edges=" << current.edges.size() << endl;
            for (const auto &g : gamma) {
                assert(live(compose(current, g), 4095).empty());
            }
            assert(live(compose(current, alpha), 4095).empty());
        }
    }
    cout << "ok" << endl;
}
