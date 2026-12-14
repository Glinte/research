// Literal binary indicator maxima for one packed lap. See carry-return-patterns.md.
#include <charconv>
#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include "carry_return_sparse.h"

namespace {
using namespace snaperz::complexity;
using Key = std::uint64_t;
using Column = std::vector<Key>;

int number(std::string_view text, int low, int high) {
    int value;
    auto end = text.data()+text.size();
    auto result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || value < low || value > high)
        throw std::invalid_argument("invalid argument");
    return value;
}

struct Lap {
    int p = 0;
    std::vector<Column> bits;

    Lap(int n, int cap) : bits(2*n) {
        List row(2*n);
        std::fill(row.begin(), row.begin()+n, 1);
        auto root = row;
        do {
            if (p == cap) throw std::runtime_error("period cap reached");
            for (int j = 0; j < 2*n; ++j) {
                if (p%64 == 0) bits[j].push_back(0);
                bits[j].back() |= Key(row[j]) << (p%64);
            }
            for (int j = 0; j+2 < 2*n; ++j)
                if (row[j]) std::swap(row[j+1], row[j+2]);
            ++p;
        } while (row != root);
    }

    Key at(int j, int t) const { return (bits[j][t/64] >> (t%64)) & 1; }
};

struct Maximum {
    std::int64_t size = 0;
    Peak best{0};
    Key winner = 0;
    int occurrences = 0;

    void measure(const Column& codes, int j, bool skip_zero = false,
                 std::int64_t bound = std::numeric_limits<std::int64_t>::max()) {
        int p = int(codes.size());
        std::unordered_map<Key, List> groups;
        for (int t = 0; t < p; ++t) {
            if (skip_zero && !codes[t]) continue;
            groups[codes[t]].push_back(t);
            if (size+std::int64_t(groups.size()) >= bound) {
                size = bound;
                return;
            }
        }
        size += groups.size();
        std::vector<std::pair<int, Key>> order;
        for (const auto& pair : groups) {
            int r = int(pair.second.size());
            if (best < Peak{j, r+1, 1}) order.emplace_back(-r, pair.first);
        }
        std::sort(order.begin(), order.end());
        for (auto [minus_r, key] : order) {
            // Every nonzero factor meets one of the recorded ones.
            if (!(best < Peak{j, 1-minus_r, 1})) break;
            const auto& ones = groups.at(key);
            Peak trial{j};
            if (p >= 1000 && -minus_r > p/8) {
                List text(p+1, 1);
                text.back() = 0;
                for (int t : ones) text[t] = 2;
                trial = peak(text, j);
            } else {
                trial = sparse_peak(ones, p, j);
            }
            if (best < trial) {
                best = trial;
                winner = key;
                occurrences = -minus_r;
            }
        }
    }
};

struct Tile {
    int j, width, mode;  // 0 ordinary, 1 wall, 2 and 3 select 01 and 00, 4 both
    int span() const { return mode ? 3 : 1; }
    bool operator<(const Tile& other) const {
        return std::tie(j, width, mode) < std::tie(other.j, other.width, other.mode);
    }
};
using Plan = std::vector<Tile>;
using Costs = std::map<Tile, int>;

// Seek a strict improvement, minimizing the number of fresh measurements.
Plan improve(int length, int limit, int bound, const Costs& costs) {
    struct Path { int fresh, mode, next; };
    std::map<std::pair<int, int>, Path> paths;
    for (int j = length-3; j >= 0; --j) {
        for (int w = 3; w <= std::min(limit, length-j); ++w) {
            Path best{length, 0, 0};
            int modes = w == 3 && j+5 <= length ? 4 : 0;
            for (int mode = 0; mode <= modes; ++mode) {
                Tile tile{j, w, mode};
                auto value = costs.find(tile);
                if (value != costs.end() && value->second >= bound) continue;
                int fresh = value == costs.end(), end = j+tile.span();
                if (end-1+w == length) {
                    if (fresh < best.fresh) best = {fresh, mode, 0};
                } else {
                    for (int a = w-1; a <= w+1; ++a) {
                        auto next = paths.find({end, a});
                        if (next != paths.end() && fresh+next->second.fresh < best.fresh)
                            best = {fresh+next->second.fresh, mode, a};
                    }
                }
            }
            if (best.fresh < length) paths[{j, w}] = best;
        }
    }
    int w = 0, fresh = length;
    for (int b = 3; b <= limit; ++b) {
        auto path = paths.find({0, b});
        if (path != paths.end() && path->second.fresh < fresh) {
            w = b;
            fresh = path->second.fresh;
        }
    }
    Plan out;
    for (int j = 0; w;) {
        auto step = paths.at({j, w});
        out.push_back({j, w, step.mode});
        j += out.back().span();
        w = step.next;
    }
    return out;
}

// The pattern determines the unseen stack length once the prefix mass is
// known. Use the high 32 bits for one plus this mass and intern longer keys.
int cost(const Lap& lap, const List& prefix, Tile tile, int bound) {
    int p = lap.p, j = tile.j;
    Column codes(p);
    List flag(p);
    std::unordered_map<std::string, Key> labels;
    for (int t = 0; t < p; ++t) {
        int u = (t+1)%p;
        Key x = prefix[u], a = lap.at(j, u);
        Key b = prefix[t]+lap.at(j, t)+lap.at(j+1, t)-x-a;
        codes[t] = ((x+1) << 32) | a | (b << 1) | (lap.at(j+2, t) << 2);
        if (tile.width > 32) {
            std::string pattern(reinterpret_cast<const char*>(&codes[t]), sizeof(Key));
            for (int i = 3; i < tile.width; ++i)
                pattern.push_back(char(lap.at(j+i, t)));
            codes[t] = labels.emplace(pattern, labels.size()+1).first->second;
            if (int(labels.size()) >= bound) return bound;
        }
        if (!a && tile.mode) {
            bool send = tile.mode == 1 ? b && 2*x == Key(j+1) :
                        tile.mode == 2 ? b : tile.mode == 3 ? !b : true;
            if (send) flag[t] = int(b)+1;
        }
    }
    if (tile.width <= 32) {
        for (int i = 3; i < tile.width; ++i)
            for (int t = 0; t < p; ++t) codes[t] |= lap.at(j+i, t) << i;
    }

    Maximum maximum;
    for (int i = 0; i < tile.span(); ++i) {
        if (tile.mode && i < 2) {
            Column visible(codes);
            for (int t = 0; t < p; ++t)
                if (flag[t]) visible[t] = 0;
            maximum.measure(visible, j+i, true, bound);
        } else {
            if (tile.mode)
                for (int t = 0; t < p; ++t) codes[t] |= Key(flag[t]) << 3;
            maximum.measure(codes, j+i, false, bound);
        }
        auto best = maximum.best;
        if (maximum.size >= bound || best.d > std::int64_t(bound-1)*best.k)
            return bound;
        if (i+1 == tile.span()) break;
        for (int t = 0; t < p; ++t) {
            Key x = codes[t], mass = (x >> 32) + (x & 1);
            if ((x & 1) && ((x ^ (x >> 1)) & 2)) x ^= 6;
            codes[t] = (mass << 32) | ((x >> 1) & 3) | (lap.at(j+i+3, t) << 2);
        }
    }
    auto best = maximum.best;
    return std::max(int(maximum.size), (best.d-1)/best.k+1);
}

void report_layout(const Lap& lap, int n, int limit) {
    Plan chosen, trial;
    for (int j = 0; j+2 < 2*n; ++j) trial.push_back({j, 3, 0});
    Costs costs;
    int bound = lap.p+1;
    List prefix(lap.p);
    int start = 0;
    while (!trial.empty()) {
        int score = 0;
        for (Tile tile : trial) {
            auto [entry, fresh] = costs.emplace(tile, 0);
            if (fresh) {
                while (start != tile.j) {
                    int step = start < tile.j ? 1 : -1;
                    int site = std::min(start, start+step);
                    for (int t = 0; t < lap.p; ++t)
                        prefix[t] += step*int(lap.at(site, t));
                    start += step;
                }
                entry->second = cost(lap, prefix, tile, bound);
            }
            score = std::max(score, entry->second);
            if (score >= bound) break;
        }
        if (score < bound) {
            chosen = trial;
            bound = score;
        }
        trial = improve(2*n, limit, bound, costs);
    }
    const char* names[] = {"", "wall", "01", "00", "both"};
    std::cout << n << ' ' << limit << ' ' << lap.p << ' ' << bound << ' ' << costs.size();
    for (Tile tile : chosen) {
        if (tile.mode) std::cout << ' ' << names[tile.mode];
        else std::cout << ' ' << tile.width;
    }
    std::cout << '\n';
}

struct ColoredStacks {
    struct Node {
        int parent, height;
        int child[2] = {-1, -1};
        char color;
    };

    std::string_view palette;
    std::vector<Node> nodes{{-1, 0, {-1, -1}, '-'}};

    explicit ColoredStacks(std::string_view palette) : palette(palette) {
        if (palette.empty() || palette.find_first_not_of("01") != std::string_view::npos)
            throw std::invalid_argument("use binary colors, starting at the rightmost zero");
    }

    int prepend(int id, int length, int bit) {
        if (bit) return nodes[id].parent;
        int height = nodes[id].height;
        int zeros = (height+length)/2;
        char color = palette[zeros%palette.size()];
        int next = nodes[id].child[color-'0'];
        if (next < 0) {
            if (nodes.size() >= std::numeric_limits<int>::max())
                throw std::length_error("too many stack nodes");
            next = int(nodes.size());
            nodes[id].child[color-'0'] = next;
            nodes.push_back({id, height+1, {-1, -1}, color});
        }
        return next;
    }

    void print(int id) const {
        if (!id) {
            std::cout << '-';
            return;
        }
        std::string label;
        for (; id; id = nodes[id].parent) label.push_back(nodes[id].color);
        std::reverse(label.begin(), label.end());
        std::cout << label;
    }
};

// Read windows from the right. The first bit is already final. Recover
// the second by conservation of the count through these two positions.
void report_colors(const Lap& lap, int n, int b, std::string_view palette) {
    ColoredStacks stacks(palette);
    List ids(lap.p), right(lap.p);
    Column codes(lap.p), raw(lap.p);
    for (int j = 2*n-1; j >= 2*n-b+2; --j)
        for (int t = 0; t < lap.p; ++t) {
            raw[t] = (raw[t] << 1) | lap.at(j, t);
            right[t] += lap.at(j, t);
        }
    Maximum maximum;
    const Key mask = (Key(1) << (b-2))-1;
    for (int j = 2*n-b; j >= 0; --j) {
        for (int t = 0; t < lap.p; ++t) {
            int u = (t+1)%lap.p;
            Key second = right[u]+lap.at(j+1, u)-right[t];
            codes[t] = (Key(ids[t]) << b) | (raw[t] << 2) | (second << 1) | lap.at(j, u);
        }
        maximum.measure(codes, j);
        if (!j) break;
        for (int t = 0; t < lap.p; ++t) {
            ids[t] = stacks.prepend(ids[t], 2*n-j-b, lap.at(j+b-1, t));
            raw[t] = ((raw[t] << 1) & mask) | lap.at(j+1, t);
            right[t] += lap.at(j+1, t);
        }
    }
    const auto& best = maximum.best;
    std::cout << n << ' ' << b << ' ' << lap.p << ' ' << maximum.size << ' '
              << best.d << ' ' << best.k << ' ' << best.site << ' ';
    for (int i = 0; i < b; ++i) std::cout << ((maximum.winner >> i) & 1);
    std::cout << ' ';
    stacks.print(int(maximum.winner >> b));
    std::cout << ' ' << maximum.occurrences << '\n';
}

void report(const Lap& lap, int n, int b, int position) {
    Column codes(lap.p);
    for (int i = 0; i < b; ++i)
        for (int t = 0; t < lap.p; ++t) codes[t] |= lap.at(i, t) << i;
    Maximum maximum;
    for (int j = 0; j <= 2*n-b; ++j) {
        if (position == -1 || position == j) maximum.measure(codes, j);
        if (position == j || j+b == 2*n) break;
        // First bit is least significant. Apply the gate, drop its control
        // and append the next untouched old bit.
        for (int t = 0; t < lap.p; ++t) {
            Key x = codes[t];
            if ((x & 1) && ((x ^ (x >> 1)) & 2)) x ^= 6;
            codes[t] = (x >> 1) | (lap.at(j+b, t) << (b-1));
        }
    }
    Peak best = maximum.best;
    std::cout << n << ' ' << b << ' ' << lap.p << ' ' << maximum.size << ' '
              << best.d << ' ' << best.k << ' ' << best.site << ' ';
    for (int i = 0; i < b; ++i) std::cout << ((maximum.winner >> i) & 1);
    std::cout << ' ' << maximum.occurrences << '\n';
}

void report_parity(const Lap& lap, int n) {
    Peak v{0}, r{0};
    List prefix(lap.p), text(lap.p+1);
    for (int j = 0; j < 2*n; ++j) {
        for (int t = 0; t < lap.p; ++t) prefix[t] ^= int(lap.at(j, t));
        if (j && j < 2*n-1) {
            for (int t = 0; t < lap.p; ++t) text[t] = 1+prefix[(t+1)%lap.p];
            v = std::max(v, peak(text, j));
        }
        if (j >= 2) {
            for (int t = 0; t < lap.p; ++t)
                text[t] = 1+(prefix[t] ^ int(lap.at(j-2, (t+1)%lap.p)));
            r = std::max(r, peak(text, j-2));
        }
    }
    std::cout << n << ' ' << lap.p << ' ' << v.d << ' ' << v.k << ' ' << v.site
              << ' ' << r.d << ' ' << r.k << ' ' << r.site << '\n';
}

void report_ties(const Lap& lap, int n) {
    Peak a{0}, r{0};
    List left(lap.p), right(lap.p), text(lap.p+1);
    for (int j = 0; j < n-1; ++j) {
        // Tape coordinate of particle j is j+P_j. Count the zeros up to
        // the next particle, then use the following tape bit for a tie.
        for (int t = 0; t < lap.p; ++t) {
            int i = left[t]+1;
            while (!lap.at(i, t)) ++i;
            right[t] = i;
        }
        for (int t = 0; t < lap.p; ++t) {
            int s = (t+1)%lap.p;
            text[t] = right[s]-left[s];
        }
        a = std::max(a, peak(text, j));
        if (j < n-2) {
            for (int t = 0; t < lap.p; ++t) {
                bool c_zero = right[t] == left[(t+1)%lap.p]+1;
                bool b_zero = lap.at(right[t]+1, t);
                text[t] = 1+(c_zero != b_zero);
            }
            r = std::max(r, peak(text, j));
        }
        std::swap(left, right);
    }
    std::cout << n << ' ' << lap.p << ' ' << a.d << ' ' << a.k << ' ' << a.site
              << ' ' << r.d << ' ' << r.k << ' ' << r.site << '\n';
}
} // namespace

int main(int argc, char** argv) {
    try {
        if ((argc == 4 || argc == 5) && std::string_view(argv[1]) == "--layout") {
            int n = number(argv[2], 2, std::numeric_limits<int>::max()/2);
            int limit = number(argv[3], 3, 2*n);
            int cap = argc == 5 ? number(argv[4], 1, std::numeric_limits<int>::max()-2) : 2000000;
            report_layout(Lap(n, cap), n, limit);
            return 0;
        }
        if ((argc == 5 || argc == 6) && std::string_view(argv[1]) == "--colors") {
            int n = number(argv[2], 2, std::numeric_limits<int>::max()/2);
            int b = number(argv[3], 3, std::min(32, 2*n));
            int cap = argc == 6 ? number(argv[5], 1, std::numeric_limits<int>::max()-2) : 2000000;
            report_colors(Lap(n, cap), n, b, argv[4]);
            return 0;
        }
        if ((argc == 3 || argc == 4) && (std::string_view(argv[1]) == "--parity"
                                      || std::string_view(argv[1]) == "--ties")) {
            int n = number(argv[2], 2, std::numeric_limits<int>::max()/2);
            int cap = argc == 4 ? number(argv[3], 1, std::numeric_limits<int>::max()-2) : 2000000;
            if (std::string_view(argv[1]) == "--parity") report_parity(Lap(n, cap), n);
            else report_ties(Lap(n, cap), n);
            return 0;
        }
        if (argc < 3 || argc > 5)
            throw std::invalid_argument("usage: patterns n b [cap [position]] | --parity/--ties n [cap] | --colors n b palette [cap] | --layout n max-b [cap]");
        int n = number(argv[1], 2, std::numeric_limits<int>::max()/2);
        int b = number(argv[2], 3, std::min(64, 2*n));
        int cap = argc >= 4 ? number(argv[3], 1, std::numeric_limits<int>::max()-2) : 2000000;
        int position = argc == 5 ? number(argv[4], 0, 2*n-b) : -1;
        report(Lap(n, cap), n, b, position);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
