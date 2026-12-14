// One reverse sweep census of the packed through-mass schedules.
// See wall-interior.md and wall-schedule.md. No wall recursion is required.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <deque>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Count = std::uint64_t;
using Id = std::uint32_t;

struct Branching {
    int number = 0;
    int largest = -1;
    void add(int next) {
        number = std::max({number, next, std::min(largest, next)+1});
        largest = std::max(largest, next);
    }
};

struct Node {
    int mass;
    Id designated;
    std::vector<Id> next;
    Count paths = 0;
    Id residual = 0;
    Branching full, tree;
};

struct Layer {
    // At a pull the last pending entry is its first child in forward time.
    std::vector<Id> pending;
    std::unordered_map<Count, Id> lookup;
    std::vector<Node> nodes;

    Id close(int mass, Layer& lower) {
        Id first = pending.empty() ? 0 : pending.back();
        Count key = (Count(mass) << 32) | first;
        if (nodes.size() >= std::numeric_limits<Id>::max())
            throw std::overflow_error("too many nodes in one layer");
        auto [it, fresh] = lookup.emplace(key, Id(nodes.size()));
        if (fresh) {
            nodes.push_back(Node{mass, first, {}, 0, 0, {}, {}});
            for (Id child : pending) lower.nodes[child].next.push_back(it->second);
        }
        pending.clear();
        return it->second;
    }
};

template <class Visit>
Count scan(int n, Visit visit) {
    std::vector<int> row(n);
    row.front() = n;
    Count period = 0;
    for (Count tick = 1; ; ++tick) {
        int mass = n;
        for (int h = n-1; h > 0; --h) {
            int& left = row[h-1];
            int& right = row[h];
            if (left && !right) {
                // Pull at time -tick. Use one interval [-period-h,-h)
                // per cut, so child lists never straddle the endpoints.
                if (left > 1 && tick > Count(h) && (!period || tick-period <= Count(h)))
                    visit(h, mass);
                right = left-1;
                left = 1;
            } else if (left) {
                ++left;
                --right;
            }
            mass -= right;
        }
        if (!period && row.front() == n) period = tick;
        if (period && tick-period == Count(n-1)) return period;
        if (tick == std::numeric_limits<Count>::max())
            throw std::overflow_error("lap exceeds the counter range");
    }
}

void census(int n) {
    std::vector<Layer> layer(n);
    Count heads = 0;
    Count period = scan(n, [&](int h, int mass) {
        if (h != 1 && layer[h].pending.empty()) return;
        if (h == 1) ++heads;
        Id node = layer[h].close(mass, layer[h-1]);
        if (h < n-1) layer[h+1].pending.push_back(node);
    });

    Count states = 0, minimized = 0, edges = 0;
    std::size_t width = 0, min_width = 0;
    for (int h = n-1; h > 0; --h) {
        auto& current = layer[h];
        if (!current.pending.empty()) throw std::logic_error("incomplete child list");
        current.lookup.clear();
        std::map<std::vector<std::pair<int, Id>>, Id> classes;
        for (Id v = 0; v < current.nodes.size(); ++v) {
            auto& node = current.nodes[v];
            std::vector<std::pair<int, Id>> signature;
            node.paths = (h == n-1);
            for (Id j : node.next) {
                const auto& next = layer[h+1].nodes[j];
                node.paths += next.paths;
                signature.emplace_back(next.mass, next.residual);
                node.full.add(next.full.number);
                if (next.designated == v) node.tree.add(next.tree.number);
                ++edges;
            }
            if (!node.paths) throw std::logic_error("dead state");
            std::sort(signature.begin(), signature.end());
            for (std::size_t k = 1; k < signature.size(); ++k)
                if (signature[k-1].first == signature[k].first)
                    throw std::logic_error("ambiguous lift");
            node.residual = classes.emplace(signature, Id(classes.size())).first->second;
        }
        states += current.nodes.size();
        minimized += classes.size();
        width = std::max(width, current.nodes.size());
        min_width = std::max(min_width, classes.size());
    }
    Branching full, tree;
    Count paths = 0, ticks = 0;
    for (const auto& head : layer[1].nodes) {
        paths += head.paths;
        ticks += head.paths*head.mass;
        full.add(head.full.number);
        tree.add(head.tree.number);
    }
    if (paths != heads || ticks != period) throw std::logic_error("failed lap check");
    std::cout << n << ' ' << period << ' ' << paths << ' ' << states << ' '
              << edges << ' ' << minimized << ' ' << width << ' ' << min_width
              << ' ' << full.number << ' ' << tree.number << std::endl;
}

// Each exact key starts with mass, an after-child flag plus one, or a
// constant one. The (tree ID, repetition count) pairs follow in reverse
// chronological order. Odd IDs have a head descendant.
using Key = std::vector<Count>;

// Width 47 already has six million different trees. Pack each key using
// positive varints and a zero terminator, with one offset per table slot.
// Hashes select probes only. Compare the entire key on every match.
class TreeTable {
    std::deque<unsigned char> data{0};
    std::vector<unsigned char> scratch;
    std::vector<Id> slots = std::vector<Id>(16);
    std::size_t used = 0;

    template <class Bytes>
    static Count hash(const Bytes& bytes, std::size_t i = 0) {
        Count x = 1;
        while (bytes[i]) x = (x ^ bytes[i++])*1099511628211ULL;
        x = (x ^ (x >> 30))*0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27))*0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    void put(Count value) {
        while (value >= 128) {
            scratch.push_back((value%128)+128);
            value >>= 7;
        }
        scratch.push_back(value);
    }

    bool matches(Id id) const {
        std::size_t offset = id >> 1;
        for (auto byte : scratch)
            if (byte != data[offset++]) return false;
        return true;
    }

    void grow() {
        std::vector<Id> next(2*slots.size());
        for (Id id : slots) {
            if (!id) continue;
            auto i = hash(data, id >> 1)%next.size();
            while (next[i]) i = (i+1)%next.size();
            next[i] = id;
        }
        slots.swap(next);
    }

public:
    std::pair<Id, bool> intern(const Key& key, bool positive) {
        scratch.clear();
        put(key[0]);
        for (std::size_t k = 1; k < key.size(); k += 2) {
            put(2*key[k]+(key[k+1] != 1));
            if (key[k+1] != 1) put(key[k+1]);
        }
        scratch.push_back(0);
        if (used*100 >= slots.size()*83) grow();
        auto i = hash(scratch)%slots.size();
        while (slots[i]) {
            if (matches(slots[i])) return {slots[i], false};
            i = (i+1)%slots.size();
        }
        if (data.size() > std::numeric_limits<Id>::max()/2)
            throw std::overflow_error("too many key bytes at one cut");
        slots[i] = Id(2*data.size()+positive);
        data.insert(data.end(), scratch.begin(), scratch.end());
        ++used;
        return {slots[i], true};
    }
};

struct ForestLayer {
    Key pending{0};
    int last_mass = 0;
    bool positive = false;
    TreeTable types;
    void add(Count id, int mass) {
        // The first event seen in reverse is the last in the child list.
        if (pending.size() == 1) last_mass = mass;
        positive |= (id%2 == 1);
        if (pending.size() >= 3 && pending[pending.size()-2] == id) {
            ++pending.back();
        } else {
            pending.push_back(id);
            pending.push_back(1);
        }
    }
};

void forest(int n, std::string_view mode) {
    std::vector<ForestLayer> layer(n);
    Count positive = 0, other = 0, runs = 0, zero_runs = 0, all = 0;
    Count root = 0, root_mass = 0;
    Count period = scan(n, [&](int h, int mass) {
        auto& current = layer[h];
        if (mode == "--forest") current.pending[0] = mass;
        else current.pending[0] = 1+(mode == "--shape" && current.pending.size() > 1
                                     && current.last_mass < mass);
        bool live = h == 1 || current.positive;
        auto [id, fresh] = current.types.intern(current.pending, live);
        if (fresh) {
            if (live) ++positive;
            else ++other;
            for (std::size_t i = 1; i < current.pending.size(); i += 2) {
                ++runs;
                if (current.pending[i]%2 == 0) ++zero_runs;
                all += current.pending[i+1];
            }
        }
        current.pending.resize(1);
        current.positive = false;
        if (h < n-1) {
            layer[h+1].add(id, mass);
        } else {
            if (root != id) {
                root = id;
                ++runs;
                if (root%2 == 0) ++zero_runs;
            }
            ++all;
        }
        if (h == 1) root_mass += mass;
    });
    for (const auto& entry : layer)
        if (entry.pending.size() != 1) throw std::logic_error("incomplete forest");
    if (period != root_mass) throw std::logic_error("failed head duration check");
    std::cout << n << ' ' << period << ' ' << positive << ' ' << other
              << ' ' << all << ' ' << runs << ' ' << zero_runs << std::endl;
}
}  // namespace

int main(int argc, char** argv) {
    try {
        std::string_view mode = argc > 1 ? argv[1] : "";
        bool trees = mode == "--forest" || mode == "--shape" || mode == "--bare";
        int first = trees ? 2 : 1;
        if (argc <= first) throw std::invalid_argument("supply one or more widths");
        for (int j = first; j < argc; ++j) {
            int n = 0;
            std::string_view input = argv[j];
            const auto end = input.data()+input.size();
            auto [ptr, error] = std::from_chars(input.data(), end, n);
            if (error != std::errc{} || ptr != end)
                throw std::invalid_argument("invalid width");
            if (n < 2) throw std::invalid_argument("width must be at least two");
            if (trees) forest(n, mode);
            else census(n);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
