// One reverse sweep census of the packed through-mass schedules.
// See wall-interior.md. No wall recursion or address table is required.
#include <algorithm>
#include <charconv>
#include <cstdint>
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

void census(int n) {
    if (n < 2) throw std::invalid_argument("width must be at least two");
    std::vector<int> row(n);
    row.front() = n;
    std::vector<Layer> layer(n);
    Count period = 0, heads = 0;
    for (Count tick = 1; ; ++tick) {
        int mass = n;
        for (int h = n-1; h > 0; --h) {
            int& left = row[h-1];
            int& right = row[h];
            if (left && !right) {
                // Pull at time -tick. Use one interval [-period-h,-h)
                // per cut, so child lists never straddle the endpoints.
                if (left > 1 && tick > Count(h) && (!period || tick-period <= Count(h))
                        && (h == 1 || !layer[h].pending.empty())) {
                    if (h == 1) ++heads;
                    Id node = layer[h].close(mass, layer[h-1]);
                    if (h < n-1) layer[h+1].pending.push_back(node);
                }
                right = left-1;
                left = 1;
            } else if (left) {
                ++left;
                --right;
            }
            mass -= right;
        }
        if (!period && row.front() == n) period = tick;
        if (period && tick-period == Count(n-1)) break;
        if (tick == std::numeric_limits<Count>::max())
            throw std::overflow_error("lap exceeds the counter range");
    }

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
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) throw std::invalid_argument("supply one or more widths");
        for (int j = 1; j < argc; ++j) {
            int n = 0;
            std::string_view input = argv[j];
            const auto end = input.data()+input.size();
            auto [ptr, error] = std::from_chars(input.data(), end, n);
            if (error != std::errc{} || ptr != end)
                throw std::invalid_argument("invalid width");
            census(n);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
