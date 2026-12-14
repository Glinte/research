// Literal factor complexity on a packed lap. See local-history-measure.md,
// idle-history.md, carry-return-gaps.md, rank-history.md, path-history.md,
// mass-kernel-positions.md, carry-return-routes.md, rank-local-pairs.md,
// rank-clock-opposite.md, rank-positive.md, rank-visible.md, rank-multiple.md
// and rank-flux-blocks.md.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "local_history_measure.h"

namespace {
using snaperz::complexity::List;
using snaperz::complexity::Peak;
using snaperz::complexity::peak;

void inverse(List& x) {
    for (int i = int(x.size())-2; i >= 0; --i) {
        if (!x[i]) continue;
        if (x[i+1]) {
            ++x[i];
            --x[i+1];
        } else {
            x[i+1] = x[i]-1;
            x[i] = 1;
        }
    }
}

// The split histories use two separate words at empty sites, and the
// same positive levels. The final lookahead can be the packed root.
void levels_at(List& column, int site, Peak& best, int& best_height,
               bool split, int next) {
    List text;
    auto record = [&](int b) {
        text.push_back(0);
        const Peak local = peak(text, site);
        std::cout << site << ' ' << b << ' ' << local.d << ' ' << local.k << '\n';
        if (best < local) {
            best = local;
            best_height = b;
        }
        text.clear();
    };
    if (split) {
        for (int b : {-1, 0}) {
            for (std::size_t t = 0; t < column.size(); ++t) {
                const int c = column[t];
                if (c >> 4) continue;
                const int d = t+1 < column.size() ? column[t+1] : next;
                const int flags = b ? (c & 4) | ((d & 4) >> 1) : c & 2;
                text.push_back(1 + flags + int(d >= 16));
            }
            record(b);
        }
    }
    // Compact the column to positions retained at each new height.
    for (int b = 0; !b || !column.empty(); ++b) {
        int kept = 0;
        for (int c : column) {
            const int height = c >> 4;
            const int flags = c & (b ? 14 : 2);
            if (!split || b) text.push_back(1 + flags + (height > b));
            if (height > b) column[kept++] = c;
        }
        column.resize(kept);
        if (!split || b) record(b);
    }
}

// Process a fixed number of sites per lap to keep peak space linear in
// the measured horizon, even when width and period are both large.
template<bool levels>
void measure(int width, int cap, int first, int stop, bool split=false) {
    constexpr int batch = 8;
    int best_height = split ? -1 : 0;
    std::array<Peak, 3> best{{{first}, {first}, {first}}};
    for (int base = first; base < stop; base += batch) {
        const int size = std::min(batch, stop-base);
        using Symbol = std::conditional_t<levels, int, std::uint16_t>;
        std::vector<std::vector<Symbol>> columns(size);
        List x(width);
        x[0] = width;
        inverse(x);
        int length = 0;
        while (x[0] != width && length < cap) {
            for (int j = 0; j < size; ++j) {
                const int i = base+j;
                const bool right = i+1 < width && x[i+1] > 0;
                if constexpr (levels) {
                    const bool left = i && x[i-1];
                    const bool birth = length ? !(columns[j].back() >> 4) : i != 0;
                    columns[j].push_back(16*x[i] + 8*birth + 4*left + 2*right);
                } else {
                    columns[j].push_back(2*x[i] + right);
                }
            }
            ++length;
            inverse(x);
        }
        if (base == first) {
            std::cout << (x[0] == width ? "lap " : "cap ") << length << '\n'
                      << (levels ? "site height d k\n" :
                          "site pair_d pair_k occupancy_d occupancy_k support_d support_k\n");
        }
        if constexpr (levels) {
            for (int j = 0; j < size; ++j) {
                const int i = base+j;
                const int next = 16*x[i] + 4*(i && x[i-1]);
                levels_at(columns[j], i, best[0], best_height, split, next);
            }
            continue;
        }
        List text(length+1);
        for (int j = 0; j < size; ++j) {
            const int site = base+j;
            std::cout << site;
            for (int kind = 0; kind < 3; ++kind) {
                for (int t = 0; t < length; ++t) {
                    int v = columns[j][t];
                    text[t] = 1 + (kind == 0 ? v : kind == 1 ? v/2 : int(v >= 2));
                }
                const Peak local = peak(text, site);
                std::cout << ' ' << local.d << ' ' << local.k;
                if (best[kind] < local) best[kind] = local;
            }
            std::cout << '\n';
        }
    }
    std::cout << std::setprecision(12);
    if constexpr (levels) {
        const auto& p = best[0];
        std::cout << (split ? "split " : "levels ") << p.site << ' ' << best_height << ' '
                  << p.d << ' ' << p.k << ' ' << double(p.d)/p.k << '\n';
        return;
    }
    const char* labels[] = {"pair", "occupancy", "support"};
    for (int k = 0; k < 3; ++k) {
        const auto& p = best[k];
        std::cout << labels[k] << ' ' << p.site << ' ' << p.d << ' ' << p.k
                  << ' ' << double(p.d)/p.k << '\n';
    }
}

// A rank column initially stores only motions and truncated gaps.
// The unbounded time field is reconstructed on its visits to each site.
enum Motion { D, U, F, J };

enum class RankMode { both, close, before, arcs, blanks };

bool has_excursions(RankMode mode) {
    return mode == RankMode::arcs || mode == RankMode::blanks;
}

struct RankPeak {
    Peak best;
    int position = 0;

    void add(Peak p, int j) {
        std::cout << ' ' << p.d << ' ' << p.k;
        if (best < p) {
            best = p;
            position = j;
        }
    }

    void print(std::string_view label) const {
        std::cout << std::setprecision(12) << label << ' ' << best.site << ' ' << position
                  << ' ' << best.d << ' ' << best.k << ' ' << double(best.d)/best.k << '\n';
    }
};

void rank_at(const std::vector<unsigned char>& column, int rank, RankMode mode,
             RankPeak& visits, RankPeak& arcs) {
    std::vector<List> stacks(rank);
    // At most one interval opens per tick. Expand only one auxiliary
    // word at a time even if a single spell spans many positions.
    std::vector<std::vector<std::pair<int, int>>> intervals(rank);
    List opened(rank, -1);
    std::unordered_map<std::uint64_t, int> codes;
    int j = 0;
    for (int t = 0; t < int(column.size()); ++t) {
        int c = column[t], motion = c/9, gap = (c/3)%3;
        if (has_excursions(mode)) {
            if (motion == U && gap) intervals[j].emplace_back(t, int(column.size()));
            if (motion == D && gap == 2) intervals[j+1].back().second = t+1;
        }
        if (mode != RankMode::both && !(mode == RankMode::close && motion == D && gap == 2))
            c -= c%3;
        int symbol = 1+c;
        if (opened[j] >= 0) {
            std::uint64_t key = 36ULL*(t-opened[j]) + c;
            auto result = codes.emplace(key, 1+int(codes.size()));
            symbol = 36 + result.first->second;
        }
        stacks[j].push_back(symbol);
        bool timed = !has_excursions(mode) && gap >= (mode == RankMode::before ? 1 : 2);
        opened[j] = motion == U && timed ? t : -1;
        j += (motion == D) - (motion == U);
    }
    for (int k = 0; k < rank; ++k) {
        if (stacks[k].empty()) continue;
        stacks[k].push_back(0);
        std::cout << rank << ' ' << k;
        visits.add(peak(stacks[k], rank), k);
        if (has_excursions(mode)) {
            List text;
            for (auto [start, end] : intervals[k]) {
                text.push_back(3 + (column[start]/3)%3);
                int depth = 1;
                for (int t = start+1; t < end; ++t) {
                    int m = column[t]/9;
                    text.push_back(1 + (mode == RankMode::blanks ? int(depth == 1) : m));
                    depth += (m == U) - (m == D);
                }
            }
            text.push_back(0);
            arcs.add(peak(text, rank), k);
        }
        std::cout << '\n';
    }
}

void rank_sweep(const List& p, List& next, List& motion) {
    const int width = int(p.size());
    for (int i = 1; i < width; ++i) {
        int gap = p[i]-next[i-1];
        motion[i] = gap > 1 ? F : gap == 1 ? U :
                    i+1 < width && p[i+1] == p[i] ? J : D;
        next[i] = p[i] + (motion[i] == D) - (motion[i] == U);
    }
}

// Position i is the sole depth-zero profile of rank i. A visit starts
// with D and ends with U, with only F between them. The next rank,
// when present, stays on one star until the U tick (excluded).
struct WallVisit {
    int start = -1, up = 0, opening = F, child = F, last = F;
    bool fresh = true;
    std::map<std::array<int, 6>, int> codes;
    List text;

    void update(int i, int t, const List& p, const List& next, const List& motion) {
        if (!i) return;
        fresh |= motion[i-1] == D || motion[i-1] == U;
        if (p[i] == i && motion[i] == U) {
            std::array<int, 6> letter{t-start-1, up, opening, child, last, i > 1 && fresh};
            text.push_back(codes.emplace(letter, int(codes.size())+1).first->second);
            fresh = false;
        }
        if (next[i] != i) return;
        if (motion[i] == D) {
            start = t;
            up = 0;
            opening = child = last = F;
        }
        if (i+1 == int(p.size())) return;
        last = motion[i+1];
        if (t == start) opening = last;
        if (last == U) ++up;
        else if (child == F) child = last;
    }
};

void wall(int width, int cap, int first, int stop) {
    constexpr int batch = 8;
    Peak best{first+1}, bit{first+1};
    for (int base = first; base < stop; base += batch) {
        int end = std::min(stop, base+batch);
        std::vector<WallVisit> visits(end-base);
        List p(width), next(width), motion(width, F);
        int t = 0;
        for (;;) {
            rank_sweep(p, next, motion);
            if (!next.back() || t == cap) break;
            for (int i = base; i < end; ++i) visits[i-base].update(i, t, p, next, motion);
            ++t;
            p.swap(next);
        }
        if (base == first)
            std::cout << (!next.back() ? "lap " : "cap ") << t << "\nrank visits d k bit_d bit_k\n";
        for (int i = base; i < end; ++i) {
            auto& v = visits[i-base];
            auto& text = v.text;
            text.push_back(0);
            auto p = peak(text, i+1);
            if (best < p) best = p;
            // The final Y step was D iff the current right gap is one.
            List letters(v.codes.size()+1);
            for (const auto& [key, c] : v.codes) letters[c] = 1+(key[4] == D);
            for (int& c : text) c = letters[c];
            auto b = peak(text, i+1);
            if (bit < b) bit = b;
            std::cout << i+1 << ' ' << text.size()-1 << ' ' << p.d << ' ' << p.k
                      << ' ' << b.d << ' ' << b.k << '\n';
        }
    }
    std::cout << std::setprecision(12) << "wall " << best.site << ' ' << best.d << ' '
              << best.k << ' ' << double(best.d)/best.k << '\n';
    std::cout << "gap " << bit.site << ' ' << bit.d << ' ' << bit.k << ' '
              << double(bit.d)/bit.k << '\n';
}

struct StarPart {
    int kind = -1, first = -1, last = -1;
    std::map<int, int> counts;

    void add(int entrance, int target) {
        if (kind < 0) {
            kind = entrance;
            first = target;
        }
        last = target;
        ++counts[target];
    }

    void append(int vertex, List& key) const {
        key.insert(key.end(), {vertex, kind, first, last, int(counts.size())});
        for (auto [target, count] : counts) {
            key.push_back(target);
            key.push_back(count);
        }
    }
};

// Sampled minima give a rooted tree at each rank. Intern just the nodes
// visited by this column and the initial path to the packed node.
struct ProfileColumn {
    struct Node {
        std::size_t parent;
        int position, opened = -1;
        List word;
        int previous = -1;
        std::vector<List> levels{};
        List stamps{};
        List hist{}, closed{};
        bool pending = false;
    };
    int width;
    std::vector<Node> nodes;
    std::unordered_map<std::uint64_t, std::size_t> children;
    std::unordered_map<std::uint64_t, int> symbols;
    std::map<int, StarPart> block;
    std::map<List, int> active_codes;
    std::size_t current = 0;
    std::map<int, List> bands;
    int run = 0, prior = J, neighbor_run = 0;
    bool run_first = false, explicit_run = false;

    ProfileColumn(int n, int i, int samples) : width(n), nodes{{0, i, -1, {}}} {
        for (int j = 0; j < i; ++j) rise(samples);
    }

    void rise(int branch) {
        auto key = std::uint64_t(current)*(width+1) + branch;
        auto [it, fresh] = children.emplace(key, nodes.size());
        if (fresh)
            nodes.push_back({current, nodes[current].position-1, -1, {}});
        current = it->second;
    }

    void record(int t, int branch, int motion, int r, int after) {
        auto& v = nodes[current];
        std::uint64_t delay = v.opened < 0 ? 0 : t-v.opened;
        auto key = 36*(delay*(width+1)+branch) + 9*motion+3*r+after;
        v.word.push_back(symbols.emplace(key, int(symbols.size())).first->second);
        v.opened = (motion == U && r == 2) ? t : -1;
        if (motion == U) rise(branch);
        else if (motion == D) current = v.parent;
    }

    // The following active event closes the pending group on this
    // column. A final incomplete group is absent from the record word.
    void active(int i, int t, int branch, const List& motion, const List& recent,
                int r, int after, const List& sampled, const List& limit, const List& drop) {
        if (i == 0) return;
        if (motion[i] != F) {
            auto& v = nodes[current];
            bool first = i > 1 && (motion[i-1] != F || v.previous < recent[i-1]);
            int delay = v.opened < 0 ? 0 : recent[i]+1-v.opened;
            List key{motion[i], r, after, delay, branch, t-recent[i]-1, int(first)};
            for (const auto& entry : block) entry.second.append(entry.first, key);
            int code = active_codes.emplace(std::move(key), int(active_codes.size())).first->second;
            v.word.push_back(code);
            v.previous = t;
            v.opened = (motion[i] == U && r == 2) ? t : -1;
            if (motion[i] == U) rise(branch);
            else if (motion[i] == D) current = v.parent;
            block.clear();
        }
        add_step(i, motion, r, sampled, limit, drop);
    }

    void add_step(int i, const List& motion, int r, const List& sampled,
                  const List& limit, const List& drop) {
        int j = i+1;
        if (j == width || motion[j] == F) return;
        // A U starts at the center. A J or D starts at a child, whose
        // index counts samples through the plateau of the current depth.
        int vertex = motion[j] == U ? -1 : sampled[drop[j]]-sampled[j+1];
        int target = motion[j] == U ? sampled[limit[j]]-sampled[j+1] :
                     motion[j] == D ? -1 : -2;
        int kind = motion[i] == U ? 1 : motion[i] == D ? 2+(r == 2) : 0;
        block[vertex].add(kind, target);
    }

    // Both kinds of stay are now pending until the next movement.
    // In groups without F, replace the entire neighbor J run by its
    // difference from this run. Preserve its order on a child.
    void moving(int i, int t, int branch, const List& motion, const List& recent,
                int r, int after, const List& sampled, const List& limit, const List& drop,
                bool detached) {
        if (i == 0) return;
        auto& v = nodes[current];
        bool first = i > 1 && (motion[i-1] == D || motion[i-1] == U ||
                               v.previous < 0 || v.previous < recent[i-1]);
        if (motion[i] == J) {
            if (!run++) run_first = first;
            explicit_run |= i > 1 && motion[i-1] == F;
        } else if (motion[i] != F) {
            if (run) first = run_first;
            explicit_run |= i > 1 && motion[i-1] == F;
            int tag = (explicit_run && run > int(detached) ? 1 : -1)*std::min(run, 2+detached);
            int left = tag < -int(detached) ? (prior == D)-(motion[i] == D) : 2;
            int delay = v.opened < 0 ? 0 : recent[i]+1-v.opened;
            int idle = t-recent[i]-1-run;
            int child = -1, shift = 2;
            List key{motion[i], r, after, delay, branch, idle, int(first), tag};
            for (auto& [u, part] : block) {
                if (!idle && part.counts.count(-2) && part.counts.at(-2) > int(detached)) {
                    child = u;
                    shift = part.counts.at(-2)-run;
                    part.counts.erase(-2);
                    part.counts[-4+shift] = 1;
                    if (part.first == -2) part.first = -4+shift;
                    if (part.last == -2) part.last = -4+shift;
                }
                part.append(u, key);
                if (idle && !detached) {
                    const auto& counts = bands[u];
                    key.push_back(int(counts.size()));
                    key.insert(key.end(), counts.begin(), counts.end());
                }
            }
            v.word.push_back(active_codes.emplace(std::move(key), int(active_codes.size())).first->second);
            // In detached mode a new child chunk closes the previous
            // histogram. Its entries are numbers of unmarked runs of
            // length >= q, including the anonymous singleton holds.
            if (detached && i > 1 && first && (run || motion[i] == D)) {
                if (v.pending) {
                    int z = active_codes.emplace(v.hist, int(active_codes.size())).first->second;
                    v.closed.push_back(z);
                }
                v.pending = true;
                v.hist.clear();
            }
            for (int q = 1; q <= run; ++q) {
                if (q > int(v.levels.size())) {
                    v.levels.emplace_back();
                    v.stamps.push_back(-1);
                }
                bool mark = q >= 2 && tag > 0 && v.stamps[q-1] <= recent[i-1];
                v.stamps[q-1] = t;
                List code{tag, left, child, shift, int(q < run), int(mark)};
                int z = active_codes.emplace(std::move(code), int(active_codes.size())).first->second;
                v.levels[q-1].push_back(z);
                if (detached && i > 1 && tag >= -1) {
                    if (q > int(v.hist.size())) v.hist.push_back(0);
                    ++v.hist[q-1];
                }
            }
            v.previous = t;
            v.opened = (motion[i] == U && r == 2) ? t : -1;
            prior = motion[i];
            if (motion[i] == U) rise(branch);
            else current = v.parent;
            block.clear();
            run = neighbor_run = 0;
            bands.clear();
            explicit_run = false;
        }
        int j = i+1;
        if (!detached && j < width && motion[j] == J) {
            if (++neighbor_run >= 2) {
                int u = sampled[drop[j]]-sampled[j+1];
                auto& counts = bands[u];
                if (int(counts.size()) < neighbor_run-1) counts.push_back(0);
                ++counts[neighbor_run-2];
            }
        } else {
            neighbor_run = 0;
        }
        add_step(i, motion, r, sampled, limit, drop);
    }

    std::size_t report(int rank, RankPeak& all, RankPeak* higher, RankPeak* hist) const {
        RankPeak top{{rank}, -1}, aux{{rank}, -1}, sums{{rank}, -1};
        std::size_t count = 0, levels = 0, groups = 0;
        List dense(symbols.size()+active_codes.size()), text;
        auto measure_word = [&](const List& word, int position, RankPeak& best) {
            // Keep the suffix-array alphabet local even at small nodes.
            int alphabet = 0;
            text.clear();
            for (int c : word) {
                if (!dense[c]) dense[c] = ++alphabet;
                text.push_back(dense[c]);
            }
            for (int c : word) dense[c] = 0;
            text.push_back(0);
            auto result = peak(text, rank);
            if (best.best < result) best = {result, position};
        };
        for (const auto& v : nodes) {
            if (v.word.empty()) continue;
            ++count;
            measure_word(v.word, v.position, top);
            for (const auto& level : v.levels) {
                ++levels;
                measure_word(level, v.position, aux);
            }
            if (!v.closed.empty()) {
                ++groups;
                measure_word(v.closed, v.position, sums);
            }
        }
        std::cout << rank << ' ' << count << ' ' << top.position << ' '
                  << top.best.d << ' ' << top.best.k;
        if (higher) {
            std::cout << ' ' << levels << ' ' << aux.position << ' '
                      << aux.best.d << ' ' << aux.best.k;
            if (higher->best < aux.best) *higher = aux;
        }
        if (hist) {
            std::cout << ' ' << groups << ' ' << sums.position << ' '
                      << sums.best.d << ' ' << sums.best.k;
            if (hist->best < sums.best) *hist = sums;
        }
        std::cout << '\n';
        if (all.best < top.best) all = top;
        return count+levels+groups;
    }
};

void profiles(int width, int step, int cap, int first, int stop, std::string_view mode) {
    const bool detached = mode == "--histograms";
    const bool stills = detached || mode == "--stills", stars = stills || mode == "--stars";
    constexpr int batch = 4;
    List sampled(width+1);
    for (int i = 0; i < width; ++i)
        sampled[i+1] = sampled[i] + (step && i%step == 0);
    RankPeak all{{first+1}, -1}, higher{{first+1}, -1}, hist{{first+1}, -1};
    std::uint64_t count = 0;
    for (int base = first; base < stop; base += batch) {
        const int end = std::min(stop, base+batch);
        std::vector<ProfileColumn> data;
        for (int i = base; i < end; ++i)
            data.emplace_back(width, i, sampled[width]-sampled[i+1]);
        List p(width), next(width), motion(width, F), limit(width), drop(width), recent(width, -1);
        int length = 0;
        for (;;) {
            rank_sweep(p, next, motion);
            if (!next.back() || length == cap) break;
            // First later depth no higher than this one. This is a
            // monotone stack linked through the previously computed limits.
            for (int i = width-1; i >= base; --i) {
                int j = i+1;
                while (j < width && j-p[j] > i-p[i]) j = limit[j];
                limit[i] = j;
                if (stars)
                    drop[i] = j < width && j-p[j] == i-p[i] ? drop[j] : j;
            }
            for (int i = base; i < end; ++i) {
                int branch = sampled[limit[i]] - sampled[i+1];
                int r = i+1 < width ? std::min(2, p[i+1]-p[i]) : 0;
                int after = i+1 < width ? std::min(2, next[i+1]-next[i]) : 0;
                if (stills)
                    data[i-base].moving(i, length, branch, motion, recent, r, after,
                                        sampled, limit, drop, detached);
                else if (stars)
                    data[i-base].active(i, length, branch, motion, recent, r, after,
                                        sampled, limit, drop);
                else
                    data[i-base].record(length, branch, motion[i], r, after);
            }
            if (stars)
                for (int i = std::max(0, base-1); i < end; ++i)
                    if (motion[i] != F && !(stills && motion[i] == J)) recent[i] = length;
            ++length;
            p.swap(next);
        }
        if (base == first)
            std::cout << (!next.back() ? "lap " : "cap ") << length
                      << "\nrank nodes position d k" << (stills ? " levels position d k" : "")
                      << (detached ? " groups position d k" : "") << '\n';
        for (int i = base; i < end; ++i)
            count += data[i-base].report(i+1, all, stills ? &higher : nullptr,
                                         detached ? &hist : nullptr);
    }
    std::cout << (stills ? "words " : "nodes ") << count << '\n';
    all.print(mode.substr(2));
    if (stills) higher.print("thresholds");
    if (detached) hist.print("groups");
}

void ranks(int width, int cap, int first, int stop, RankMode mode) {
    constexpr int batch = 8;
    RankPeak visits{{first+1}}, arcs{{first+1}};
    for (int base = first; base < stop; base += batch) {
        const int size = std::min(batch, stop-base);
        std::vector<std::vector<unsigned char>> columns(size);
        List p(width), next(width), motion(width, F);
        int length = 0;
        for (;;) {
            rank_sweep(p, next, motion);
            if (!next.back() || length == cap) break;
            for (int j = 0; j < size; ++j) {
                int i = base+j, r = 0, after = 0;
                if (i+1 < width) {
                    r = std::min(2, p[i+1]-p[i]);
                    after = std::min(2, next[i+1]-next[i]);
                }
                columns[j].push_back(9*motion[i]+3*r+after);
            }
            ++length;
            p.swap(next);
        }
        if (base == first) {
            std::cout << (!next.back() ? "lap " : "cap ") << length
                      << (has_excursions(mode) ? "\nrank position visit_d visit_k arc_d arc_k\n"
                                               : "\nrank position d k\n");
        }
        for (int j = 0; j < size; ++j)
            rank_at(columns[j], base+j+1, mode, visits, arcs);
    }
    visits.print(has_excursions(mode) ? "visits" : mode == RankMode::close ? "close" :
                 mode == RankMode::before ? "before" : "ranks");
    if (has_excursions(mode)) arcs.print(mode == RankMode::arcs ? "arcs" : "blanks");
}

// A route to the immediate successor carries a site fixed by the step.
// Two consecutive farther routes coincide, so one 45-bit triple suffices
// for both, with a bit for each route indicating whether it was immediate.
std::uint64_t triple(int a, int b, int c) {
    return (std::uint64_t(a) << 30) | (std::uint64_t(b) << 15) | c;
}

// A threshold word filters out the earlier colors, retaining just
// the motion and whether this color hits the threshold itself.
RankPeak mask_peak(List& raw, int i, int n) {
    RankPeak top{{i}, -1};
    List text;
    for (int k = i+2; k <= n+1 && !raw.empty(); ++k) {
        if (k == n) continue;
        text.clear();
        int kept = 0;
        for (int tag : raw) {
            const bool hit = (tag-1)/3 == k;
            text.push_back(1+(tag-1)%3+3*hit);
            if (!hit) raw[kept++] = tag;
        }
        raw.resize(kept);
        text.push_back(0);
        auto p = peak(text, i);
        if (top.best < p) top = {p, k};
    }
    return top;
}

constexpr std::string_view digit_names = "KURVW";
using DigitPeaks = std::array<RankPeak, digit_names.size()>;

DigitPeaks digit_peaks(const List& left_span, const List& gains, int i, int n) {
    DigitPeaks peaks;
    peaks.fill(RankPeak{{i}, -1});
    for (int t = 0; t == 0 || (1 << t) < n; ++t) {
        const int unit = 1 << t;
        std::array<List, digit_names.size()> lists;
        for (std::size_t p = 0; p < gains.size(); ++p) {
            const int l = left_span[p]%2, g = left_span[p]/2, c = gains[p];
            const int u = g ? ((g-1) >> t)&1 : 0;
            if (g) lists[0].push_back(1+2*l+u);
            if (!l) continue;
            // Carry into this digit from the lower t positions.
            const int low = (g ? (g-1)%unit+1 : 0) - c%unit - (g-c)%unit;
            const int r = low/unit;
            lists[1].push_back(g ? 1+u : 3);
            if (t) lists[2].push_back(2+r);
            lists[3].push_back(1+((c >> t)&1)+(((g-c) >> t)&1));
            lists[4].push_back(2+u+r);
        }
        for (std::size_t j = 0; j < lists.size(); ++j) {
            lists[j].push_back(0);
            const auto p = peak(lists[j], i);
            if (peaks[j].best < p) peaks[j] = {p, t};
        }
    }
    return peaks;
}

// One byte per site and tick for the modes that need the whole packed lap.
// The head has no episodes, but its right collision bit is still present.
using Incident = std::vector<unsigned char>;
enum { hit_a = 1, hit_c = 2, episode = 4, sparse_a = 8, sole_c = 16,
       multiple_a = 32, chain_end = 64, unit_pile = 128 };

void mark_episodes(Incident& word, bool after_selected, bool multiple = false) {
    struct Run { int birth, first, end; };
    std::vector<Run> runs;
    const int size = int(word.size());
    // The episode preceding the first one is the last one on the lap.
    // A selected episode has a nonempty prefix without a left hit.
    int last = size;
    while (last && !(word[last-1] & episode)) --last;
    while (last && (word[last-1] & hit_a)) --last;
    bool previous = last && (word[last-1] & episode);
    for (int t = 0; t < size;) {
        if (!(word[t] & episode)) {
            ++t;
            continue;
        }
        const int birth = t;
        int first = -1, discharges = 0;
        while (t < size && (word[t] & episode)) {
            if (first < 0 && (word[t] & hit_a)) first = t;
            if (!(word[t] & hit_c)) ++discharges;
            ++t;
        }
        const bool selected = first > birth;
        if (multiple) {
            runs.push_back({birth, first, t});
            if (discharges > 1) word[first] |= multiple_a;
        }
        if (selected) {
            if (previous == after_selected && (word[birth] & hit_c)) word[first] |= sparse_a;
            if (after_selected && discharges == 1) word[first] |= sole_c;
        }
        previous = selected;
    }
    // At an interior run of a short-gap chain both neighbors also discharge
    // multiple times. Test the two empty lengths across the cyclic seam too.
    for (std::size_t i = 0; i < runs.size(); ++i) {
        const auto& cur = runs[i];
        if (!(word[cur.first] & multiple_a)) continue;
        const auto& prev = i ? runs[i-1] : runs.back();
        const auto& next = i+1 == runs.size() ? runs.front() : runs[i+1];
        const int before = cur.birth-prev.end+(i ? 0 : size);
        const int after = next.birth-cur.end+(i+1 == runs.size() ? size : 0);
        if (before > 3 || after > 3 ||
            !(word[prev.first] & multiple_a) || !(word[next.first] & multiple_a))
            word[cur.first] |= chain_end;
    }
}

// The all-width marking in rank-flux-visible.md. A silent wait marks its
// birth. Only consecutive visible runs with multiple discharges on both
// sides produce a gap letter. All alphabet values are shifted past zero.
struct FluxTrace {
    bool started = false, silent = false, multiple = false, selected = false;
    bool previous_multiple = false, hidden = false, sent = false;

    void tick(bool left, int pile, bool right, List& mask, List& gaps) {
        mask.push_back(1 + (pile && left));
        if (!pile) return;
        if (!started) {
            started = true;
            selected = !left;
            silent = pile == 1 && !right;
            multiple = false;
            if (silent && selected) mask.back() = 5;
        }
        if (left && selected) {
            if (!silent) mask.back() = 3 + multiple;
            selected = false;
        }
        if (right) return;
        if (!left) {
            multiple = true;
            return;
        }
        started = false;
        if (silent) {
            hidden = true;
            return;
        }
        if (multiple && previous_multiple)
            gaps.push_back(1 + 2*hidden + sent);
        previous_multiple = multiple;
        sent = pile > 1;
        hidden = false;
    }
};

// Compare W,B,P, the A,D,E of rank-flux-tokens.md, or the prediction
// readings of rank-flux-erasure-split.md and rank-wait-positive.md.
// The initial zero gap includes the tail of the lap.
void first_hit_words(const Incident& word, std::array<List, 6>& words, std::string_view mode) {
    auto& waits = words[0];
    auto& blocks = words[1];
    auto& propagated = words[2];
    const bool prediction = mode == "--prediction";
    std::unordered_map<int, int> symbols;
    const int size = int(word.size());
    int last = size;
    while (last && !(word[last-1] & hit_a)) --last;
    last -= size;
    waits.resize(size);
    for (int t = 0; t < size; ++t) waits[t] = 1 + (word[t] & hit_a);
    blocks = waits;
    if (!prediction) propagated = waits;

    // At the root the right neighbor is empty. Later we need only know
    // whether propagation could recover this bit, regardless of its value.
    bool known = true, previous_ordinary = false;
    int previous_hits = 0;
    for (int t = 0; t < size;) {
        if (!(word[t] & episode)) {
            ++t;
            continue;
        }
        const int birth = t;
        const bool right = word[t] & hit_c;
        const bool silent = (word[t] & unit_pile) && !right;
        bool multiple = false;
        while (t < size && !(word[t] & hit_a)) {
            if (!(word[t] & hit_c)) multiple = true;
            ++t;
        }
        if (t == size) throw std::logic_error("occupied episode without a left hit");
        const int first = t;
        while (t < size && (word[t] & hit_a)) ++t;
        const int hits = t-first, gap = first-last;
        if (prediction || mode == "--tokens") {
            // Leave A plain. D stores (u,I), E stores (u,Q,W).
            // A wait at a silent birth still has both length bits clear.
            const bool q = !silent && t-birth > 1;
            const bool w = !silent && (first > birth || !(word[birth] & unit_pile));
            if (prediction) {
                const int a = first-birth;
                blocks[first] = 2 + (a > 0) + 2*q;
                waits[first] = blocks[first] + 4*w;
                // Omit silent waits. Keep ordinary singletons. Positive
                // retained a always has Q one, so two special keys suffice.
                if (!a || q) {
                    int key = a ? a : -int(q);
                    propagated.push_back(symbols.try_emplace(key, int(symbols.size())+1).first->second);
                    words[3].push_back(a+1);
                    if (q) words[4].push_back(a+1);
                    if (a) words[5].push_back(a);
                }
                last = t;
                continue;
            }
            blocks[first] = 2 + right + 2*(!silent && multiple);
            propagated[first] = 2 + right + 2*q + 4*w;
            last = t;
            continue;
        }
        const int label = first == birth ? 1 : silent ? 4 : multiple ? 3 : 2;
        const int block = label == 2 && hits > 1 ? 1 : label == 3 && right ? 5 : label;
        int kept = block;
        if (block == 2 && (gap <= 5 || known)) kept = 1;
        if (block == 5 && (gap == 2 || known)) kept = 3;
        // Zero is reserved for the suffix array terminator.
        waits[first] = 1+label;
        blocks[first] = 1+block;
        propagated[first] = 1+kept;
        known = label == 4 || (label == 3 && (gap == 2 || hits == 1)) ||
                (label == 2 && (gap <= 5 || hits == 1)) ||
                (gap == 1 && (previous_hits > 1 || previous_ordinary));
        previous_ordinary = label == 1;
        previous_hits = hits;
        last = t;
    }
}

// On the last discharge of each visible episode start its gap letter.
// Later invisible episodes set the hidden bit until the next visible drop.
struct VisibleTrace {
    bool started = false, multiple = false;
    int hits = 0, gamma = 0;

    void tick(bool left, int pile, bool right, List& gaps, List& drops,
              std::unordered_map<std::uint64_t, int>& codes) {
        if (!pile) return;
        const bool visible = started || pile > 1;
        started = true;
        hits += left;
        if (right) {
            ++gamma;
            return;
        }
        if (!left) {
            multiple = true;
            gamma = 0;
            return;
        }
        // The drop leaves the right site occupied exactly for pile > 1.
        if (visible) {
            gaps.push_back(1 + (pile > 1));
            // b is positive, so leading zero identifies (b,-1,-1).
            auto key = multiple ? triple(hits, gamma, pile-1) : triple(0, 0, hits);
            drops.push_back(codes.try_emplace(key, int(codes.size())+1).first->second);
        } else if (!gaps.empty()) {
            gaps.back() |= 4;
        }
        *this = {};
    }
};

void read_incident(const Incident& word, List& text, bool opposite, int mask) {
    const int size = int(word.size());
    text.reserve(size+1);
    text.resize(size);
    if (opposite) {
        // Reflect around tick zero, leaving the initial root in place.
        for (int t = 0; t < size; ++t)
            text[t] = 1 + (word[t] & hit_a) + (word[t ? size-t : 0] & hit_c);
    } else {
        for (int t = 0; t < size; ++t) text[t] = 1 + (word[t] & mask);
    }
}

// Keep the previous episode's selection bit through the following gap.
// On its drop record R and default F=r=0. Complete the record only if the
// next birth occurs in this lap. At birth x' = 1+x*right-left, so a
// one-tick episode is exactly a birth with left present and right absent.
struct SingletonTrace {
    bool occupied = false, selected = false, all_units = false;

    void tick(bool left, int pile, bool right, List& full, List& sparse, List& both) {
        const bool s = pile > 0;
        if (s && !occupied) {
            if (selected) {
                const bool singleton = left && !right;
                const bool r = !left && full.back() == 2;
                full.back() += 2*singleton;
                sparse.back() = 1 + 2*singleton + r;
                both.back() = 1 + r;
            }
            selected = !left;
            // Until the next selected run, each unselected birth extends
            // the same gap. This also handles a gap ending at the return.
            if (!selected && !both.empty()) {
                all_units = all_units && !right && pile == 1;
                both.back() = 1 + 2*all_units;
            }
        } else if (!s && occupied && selected) {
            full.push_back(1 + right);
            sparse.push_back(1);
            both.push_back(1);
            all_units = true;
        }
        occupied = s;
    }
};

// These words include the initial root. As in other modes the cap counts
// additional nonroot rows. Report the actual number of input ticks here.
void idle(int n, int cap, int first, int stop, std::string_view mode) {
    constexpr int batch = 6;
    constexpr int fields = 6;
    const bool masks = mode == "--masks", gaps = masks || mode == "--gaps";
    const bool digits = mode == "--digits", collisions = mode == "--collisions";
    const bool opposite = mode == "--opposite", positive = mode == "--positive";
    const bool singletons = mode == "--singletons", visible = mode == "--visible";
    const bool multiple = mode == "--multiple", flux = mode == "--flux";
    const bool tokens = mode == "--tokens", prediction = mode == "--prediction";
    const bool first_hits = tokens || prediction || mode == "--first-hits";
    const bool incident_words = opposite || positive || visible || multiple;
    if ((positive || singletons || visible || multiple) && n % 2)
        throw std::invalid_argument("episode measurements require even width");
    const bool direct = gaps || digits || collisions || incident_words || singletons || flux || first_hits;
    DigitPeaks digit_best;
    digit_best.fill(RankPeak{{first}, -1});
    RankPeak top{{first}, -1};
    const std::string_view names = opposite ? "V" : positive ? "AC" : visible ? "EGD" :
                                   multiple ? "EIFV" : flux ? "ED" : tokens ? "ADE" :
                                   prediction ? "FMJUV+" : first_hits ? "WBP" : singletons ? "RrB" :
                                   collisions ? "DE" : gaps ? "DCRAHW" : "VTEFKB";
    Peak marked{first};
    std::array<Peak, fields> best;
    best.fill(Peak{first});
    for (int base = first; base < stop; base += batch) {
        const int size = std::min(batch, stop-base);
        std::vector<std::array<List, fields>> data(size);
        std::array<Incident, batch> incident;
        std::array<SingletonTrace, batch> traces;
        std::array<VisibleTrace, batch> episodes;
        std::array<FluxTrace, batch> fluxes;
        std::array<std::unordered_map<std::uint64_t, int>, batch> codes;
        List x(n), y(n), c(size), h(size);
        x[0] = n;
        int ticks = 0;
        do {
            if (ticks == std::numeric_limits<int>::max()-1)
                throw std::invalid_argument("lap too long for suffix array");
            if (!direct) {
                y = x;
                inverse(y);
            }
            for (int j = 0; j < size; ++j) {
                const int i = base+j;
                const bool l = i && x[i-1], s = x[i], u = i+1 < n && x[i+1];
                auto& w = data[j];
                if (flux) {
                    fluxes[j].tick(l, x[i], u, w[0], w[1]);
                    continue;
                }
                if (singletons) {
                    traces[j].tick(l, x[i], u, w[0], w[1], w[2]);
                    continue;
                }
                if (incident_words || first_hits) {
                    incident[j].push_back(s ? hit_a*l + hit_c*u + episode*(i > 0)
                                              + unit_pile*(first_hits && x[i] == 1) : 0);
                    if (visible) episodes[j].tick(l, x[i], u, w[1], w[2], codes[j]);
                    continue;
                }
                if (collisions) {
                    // D reads both incident edges together. E reads the left edge.
                    w[0].push_back(1 + 2*(l && s) + (s && u));
                    w[1].push_back(1 + (l && s));
                    continue;
                }
                if (digits) {
                    if (s && !u) {
                        w[0].push_back(2*h[j]+l);
                        w[1].push_back(c[j]);
                    }
                } else if (gaps) {
                    if (s && !u) {
                        int k = i+2;
                        while (k < n && !x[k]) ++k;
                        if (k >= n) k = n+1;
                        const bool give = x[i] > 1;
                        w[4].push_back(2+3*k+(give ? 1 : -int(l)));
                        if (masks) continue;
                        // Each of x-1, c, h and k-i-2 fits in 15 bits.
                        const auto d = (triple(x[i]-1, c[j], h[j]) << 16) | ((k-i-2) << 1) | l;
                        w[0].push_back(codes[j].try_emplace(d, int(codes[j].size())+1).first->second);
                        w[2].push_back(1+4*k+2*give+l);
                        w[3].push_back(1+2*give+l);
                    }
                    if (masks) continue;
                    // Store the permanent color in a separate column at site 0.
                    if (!i || (!l && s)) {
                        int q = !i ? n-1 : i-2;
                        while (!x[q]) --q;
                        w[i ? 1 : 5].push_back(2+(x[q] > 1 ? 1 : -int(q && x[q-1])));
                    }
                } else if (!l || !s || !u) {
                    const int gap = s && !u && h[j];
                    const int give = x[i] > 1 && !u;
                    const int core = 4*s+2*(y[i] > 0)+u;
                    w[0].push_back(1+4*core+2*gap+give);
                    if (!s || !u) w[2].push_back(1+4*s+2*u+give);
                }
                if (!direct && s && !u) {
                    const auto t = triple(l, c[j], h[j]-c[j]);
                    w[1].push_back(codes[j].try_emplace(t, int(codes[j].size())+1).first->second);
                    w[3].push_back(1+2*c[j]+l);
                    if (h[j]) w[4].push_back(1+2*h[j]+l);
                    if (l) w[5].push_back(1+h[j]);
                }
                c[j] = s && u ? c[j]+!l : 0;
                h[j] = s && u ? h[j]+1 : 0;
            }
            if (direct) inverse(x);
            else x.swap(y);
            ++ticks;
        } while (x[0] != n && ticks <= cap);
        if ((incident_words || first_hits || singletons || flux) && x[0] != n)
            throw std::invalid_argument("row cap too small for a complete packed lap");
        if (base == first) {
            std::cout << (x[0] == n ? "lap " : "cap ") << ticks << "\nsite";
            if (masks) {
                std::cout << " threshold d k";
            } else if (digits) {
                for (auto k : digit_names)
                    std::cout << " " << k << "_bit " << k << "_d " << k << "_k";
            } else {
                for (char name : names)
                    std::cout << " " << name << "_d " << name << "_k";
            }
            std::cout << '\n';
        }
        List scratch;
        for (int j = 0; j < size; ++j) {
            std::cout << base+j;
            if (masks) {
                auto local = mask_peak(data[j][4], base+j, n);
                std::cout << ' ' << local.position << ' ' << local.best.d << ' '
                          << local.best.k << '\n';
                if (top.best < local.best) top = local;
                continue;
            }
            if (digits) {
                auto local = digit_peaks(data[j][0], data[j][1], base+j, n);
                for (std::size_t k = 0; k < local.size(); ++k) {
                    auto [value, bit] = local[k];
                    std::cout << ' ' << bit << ' ' << value.d << ' ' << value.k;
                    if (digit_best[k].best < value) digit_best[k] = local[k];
                }
                std::cout << '\n';
                continue;
            }
            if (positive || visible || multiple) mark_episodes(incident[j], positive, multiple);
            if (first_hits)
                first_hit_words(incident[j], data[j], mode);
            if (singletons) {
                // The return root can expose a final drop, never a new birth.
                auto& w = data[j];
                traces[j].tick(false, 0, false, w[0], w[1], w[2]);
                const auto& b = w[2];
                if (!b.empty() && !std::equal(b.begin(), b.end()-1, b.rbegin()+1))
                    throw std::logic_error("singleton gap word before its tail is not a palindrome");
            }
            for (std::size_t k = 0; k < names.size(); ++k) {
                const bool from_mask = incident_words && (!visible || k == 0);
                auto& text = from_mask ? scratch : data[j][k];
                if (from_mask) {
                    constexpr int flags[] = {0, multiple_a, chain_end, sparse_a};
                    const int mask = multiple ? hit_a | flags[k] :
                                     k == 1 ? hit_c | sole_c : hit_a | sparse_a;
                    read_incident(incident[j], text, opposite, mask);
                }
                text.push_back(0);
                const Peak local = peak(text, base+j);
                std::cout << ' ' << local.d << ' ' << local.k;
                if (best[k] < local) best[k] = local;
                if (positive && marked < local) marked = local;
            }
            std::cout << '\n';
        }
    }
    if (masks) return top.print("masks");
    if (digits) {
        for (std::size_t k = 0; k < digit_best.size(); ++k)
            digit_best[k].print(digit_names.substr(k, 1));
        return;
    }
    for (std::size_t k = 0; k < names.size(); ++k) {
        auto [site, d, length] = best[k];
        std::cout << names[k] << ' ' << site << ' ' << d << ' ' << length << ' '
                  << std::setprecision(14) << double(d)/length << '\n';
    }
    if (positive)
        std::cout << "P " << marked.site << ' ' << marked.d << ' ' << marked.k << ' '
                  << double(marked.d)/marked.k << '\n';
}

// Carry the threshold of each route instead of storing the neighbor name.
// Both the old and new histories are measured on the same active events.
void routes(int width, int cap, int first, int stop) {
    constexpr int batch = 4;
    struct Event {
        std::uint16_t left, right;
        unsigned char motion;
        bool resume;
    };
    const char* names[] = {"left", "right", "gate", "in", "out", "near", "forward", "back"};
    std::array<RankPeak, 8> best;
    best.fill(RankPeak{{first}});
    for (int base = first; base < stop; base += batch) {
        const int size = std::min(batch, stop-base);
        std::array<std::vector<Event>, batch> records;
        List p(width), next(width), motion(width, F), active(width+1);
        int ticks = 0;
        for (;;) {
            rank_sweep(p, next, motion);
            if (!next.back() || ticks == cap) break;
            int count = 1;
            for (int i = 1; i < width; ++i)
                if (motion[i] != F) active[count++] = i;
            active[count] = width;
            for (int k = 1; k < count; ++k) {
                int i = active[k], b = i-base;
                if (b < 0 || b >= size) continue;
                records[b].push_back({std::uint16_t(active[k-1]), std::uint16_t(active[k+1]),
                                      (unsigned char)motion[i], p[i]-p[i-1] > 1});
            }
            ++ticks;
            p.swap(next);
        }
        if (base == first) {
            std::cout << (!next.back() ? "lap " : "cap ") << ticks << "\ncut";
            for (auto label : names)
                std::cout << ' ' << label << "_threshold " << label << "_d " << label << "_k";
            std::cout << '\n';
        }
        for (int b = 0; b < size; ++b) {
            int i = base+b;
            std::array<RankPeak, 8> row;
            row.fill(RankPeak{{i}});
            List text;
            auto record = [&](int t, int endpoint) {
                if (!text.empty()) {
                    text.push_back(0);
                    Peak x = peak(text, i);
                    if (row[t].best < x) row[t] = RankPeak{x, endpoint};
                    text.clear();
                }
            };
            for (int t = 0; t < 6; ++t) {
                for (auto e : records[b]) {
                    bool l = e.left == i-1, r = e.right == i+1;
                    int flags = 4*e.motion + 2*l + e.resume;
                    int code[] = {e.left, 2*e.right+e.resume, 2*flags+r,
                                  2*e.motion+l, 2*e.motion+r, 2*r+e.resume};
                    text.push_back(1+code[t]);
                }
                record(t, 0);
            }
            List out, in;
            int left = i-1, right = i+1;
            for (auto e : records[b]) {
                if (e.right > i+1) out.push_back(3*e.right + (right == i+1 ? 2 : e.resume));
                if (e.left < i-1) in.push_back(2*e.left + (left == i-1));
                left = e.left;
                right = e.right;
            }
            for (int j = i+2; j < width && !out.empty(); ++j) {
                int kept = 0;
                for (int a : out) {
                    text.push_back(1+2*(a%3)+(a/3 == j));
                    if (a/3 > j) out[kept++] = a;
                }
                out.resize(kept);
                record(6, j);
            }
            for (int h = 1; h <= i-2 && !in.empty(); ++h) {
                int kept = 0;
                for (int a : in) {
                    text.push_back(1+2*std::min(2, a/2-h)+(a%2));
                    if (a/2 > h) in[kept++] = a;
                }
                in.resize(kept);
                record(7, h);
            }
            std::cout << i;
            for (int t = 0; t < 8; ++t) {
                std::cout << ' ' << row[t].position;
                best[t].add(row[t].best, row[t].position);
            }
            std::cout << '\n';
        }
    }
    for (int t = 0; t < 8; ++t) best[t].print(names[t]);
}

void gates(int width, int cap, int first, int stop, bool positions, bool branches) {
    constexpr int batch = 4;
    std::array<RankPeak, 7> best;
    best.fill(RankPeak{{first}});
    const char* labels[] = {"left", "right", "gate", "site", "edge", "source",
                            "depart", "edge", "source", "arrive", "parent", "gap", "direct"};
    const int fields = branches ? 7 : 3;
    const int offset = branches ? 6 : 3*positions;
    for (int base = first; base < stop; base += batch) {
        const int size = std::min(batch, stop-base);
        const int sites = positions ? width : 1;
        std::vector<std::array<List, 7>> stacks(size*sites);
        std::array<std::uint64_t, batch> prior{};
        std::array<std::unordered_map<std::uint64_t, int>, batch> departures, sources, arrivals, gaps;
        auto encode = [](auto& codes, std::uint64_t value) {
            return codes.try_emplace(value, int(codes.size())+1).first->second;
        };
        List p(width), next(width), motion(width, F), active(width+1);
        int ticks = 0;
        for (;;) {
            rank_sweep(p, next, motion);
            if (!next.back() || ticks == cap) break;
            int count = 1;
            for (int i = 1; i < width; ++i)
                if (motion[i] != F) active[count++] = i;
            active[count] = width;
            for (int k = 1; k < count; ++k) {
                int i = active[k], b = i-base;
                if (b < 0 || b >= size) continue;
                int h = active[k-1], j = active[k+1];
                bool direct = h == i-1, resume = p[i]-p[i-1] > 1;
                int flags = 4*motion[i]+2*direct+resume;
                if (!positions) {
                    stacks[b][0].push_back(1+h);
                    stacks[b][1].push_back(1+2*j+resume);
                    stacks[b][2].push_back(1+2*flags+(j == i+1));
                    continue;
                }
                auto route = j == i+1 ? 0 : triple(j-1, j < width ? next[j-1] : 0, next[i+1]-1);
                int z = p[i], r = next[i-1];
                int parent = direct ? motion[h] : F;
                if (branches) {
                    auto& site = stacks[b*sites+z];
                    auto& edge = stacks[b*sites+r];
                    site[0].push_back(encode(departures[b], (route << 2) | motion[i]));
                    edge[1].push_back(1+2*(motion[i] == U)+direct);
                    site[3].push_back(encode(arrivals[b], (prior[b] << 2) | motion[i]));
                    site[4].push_back(1+2*motion[i]+direct);
                    site[5].push_back(encode(gaps[b], 2*(prior[b] >> 15)+resume));
                    if (direct && h) edge[6].push_back(1+2*parent+resume);
                } else {
                    auto code = ((route | prior[b]) << 6) | (4*flags + 2*!route + !prior[b]);
                    stacks[b*sites+z][0].push_back(encode(departures[b], code));
                    stacks[b*sites+r][1].push_back(1+8*motion[i]+2*parent+resume);
                }
                prior[b] = route;
                auto source = direct ? triple(h, r, r) : triple(h, p[h], next[h]);
                stacks[b*sites+r][2].push_back(encode(sources[b], source));
            }
            ++ticks;
            p.swap(next);
        }
        if (base == first) {
            std::cout << (!next.back() ? "lap " : "cap ") << ticks << "\ncut position";
            for (int t = 0; t < fields; ++t) {
                auto label = labels[t+offset];
                std::cout << ' ' << label << "_d " << label << "_k";
            }
            std::cout << '\n';
        }
        for (int b = 0; b < size; ++b) {
            for (int z = 0; z < sites; ++z) {
                auto& words = stacks[b*sites+z];
                if (words[0].empty() && words[1].empty()) continue;
                std::cout << base+b << ' ' << z;
                for (int t = 0; t < fields; ++t) {
                    words[t].push_back(0);
                    best[t].add(peak(words[t], base+b), z);
                }
                std::cout << '\n';
            }
        }
    }
    for (int t = 0; t < fields; ++t) best[t].print(labels[t+offset]);
}

// At vertex (i,j), only the three input bits of the gate are recorded.
// Recover j from the initial height and the preceding motions in its column.
void paths(int width, int cap, int first, int stop) {
    constexpr int batch = 16;
    RankPeak visits{{first+1}};
    const int length = 2*width;
    for (int base = first; base < stop; base += batch) {
        const int size = std::min(batch, stop-base);
        std::vector<std::vector<unsigned char>> columns(size);
        List bits(length+1);
        std::fill_n(bits.begin(), width, 1);
        int ticks = 0;
        bool packed;
        for (;;) {
            std::array<unsigned char, batch> codes;
            int control = 0, carry = 1;
            for (int i = 0; i < length; ++i) {
                int right = bits[i+1];
                if (base <= i && i < base+size)
                    codes[i-base] = 4*control + 2*carry + right;
                int change = -control & (carry ^ right);
                bits[i] = control = carry ^ change;
                carry = right ^ change;
            }
            packed = std::find(bits.begin(), bits.begin()+width, 0) == bits.begin()+width;
            if (packed || ticks == cap) break;
            for (int j = 0; j < size; ++j) columns[j].push_back(codes[j]);
            ++ticks;
        }
        if (base == first)
            std::cout << (packed ? "lap " : "cap ") << ticks << "\nindex ones d k\n";
        for (int k = 0; k < size; ++k) {
            int i = base+k+1;
            std::vector<List> stacks(width+1);
            int j = std::min(width, i);
            for (int code : columns[k]) {
                stacks[j].push_back(1+code);
                j += (code == 5) - (code == 6);
            }
            for (j = (i+1)/2; j <= std::min(width, i); ++j) {
                if (stacks[j].empty()) continue;
                stacks[j].push_back(0);
                std::cout << i << ' ' << j;
                visits.add(peak(stacks[j], i), j);
                std::cout << '\n';
            }
        }
    }
    visits.print("paths");
}

int parse(std::string_view s) {
    int value;
    auto end = s.data()+s.size();
    auto result = std::from_chars(s.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || value < 0)
        throw std::invalid_argument("expected nonnegative integers");
    return value;
}
}  // namespace

int main(int argc, char** argv) {
    try {
        const bool split = argc > 1 && std::string_view(argv[1]) == "--split";
        const bool levels = split || (argc > 1 && std::string_view(argv[1]) == "--levels");
        const std::string_view opt = argc > 1 ? argv[1] : "";
        const RankMode mode = opt == "--blanks" ? RankMode::blanks :
                              opt == "--arcs" ? RankMode::arcs : opt == "--close" ? RankMode::close :
                              opt == "--before" ? RankMode::before : RankMode::both;
        const bool sampled = opt == "--histograms" || opt == "--stills" ||
                             opt == "--stars" || opt == "--profiles";
        const bool particles = sampled || opt == "--ranks" || opt == "--wall" || mode != RankMode::both;
        const bool binary = opt == "--paths";
        const bool active = opt == "--gates" || opt == "--active" || opt == "--routes" || opt == "--branches";
        const bool receiving = opt == "--singletons" || opt == "--visible" ||
                               opt == "--multiple" || opt == "--flux" || opt == "--first-hits" ||
                               opt == "--tokens" || opt == "--prediction";
        const bool hidden = opt == "--idle" || opt == "--gaps" || opt == "--masks" ||
                            opt == "--digits" || opt == "--collisions" ||
                            opt == "--opposite" || opt == "--positive" || receiving;
        if (levels || particles || binary || active || hidden) {
            --argc;
            ++argv;
        }
        if (sampled && (argc < 3 || argc > 5))
            throw std::invalid_argument("usage: measure [--profiles | --stars | --stills | --histograms] width sample-step [max-nonroot-rows [rank]]");
        if (!sampled && (argc < 2 || argc > 4))
            throw std::invalid_argument("usage: measure [--levels | --split | --idle | --collisions | --opposite | --positive | --singletons | --visible | --multiple | --flux | --first-hits | --tokens | --prediction | --gaps | --masks | --digits | --ranks | --wall | --close | --before | --arcs | --blanks | --paths | --gates | --active | --routes | --branches] width [max-nonroot-rows [site-rank-or-index]]");
        const int width = parse(argv[1]);
        const int limit = std::numeric_limits<int>::max()-1;
        const int step = sampled ? parse(argv[2]) : 0;
        const int cap = argc >= 3+sampled ? parse(argv[2+sampled]) : limit;
        const int first = argc == 4+sampled ? parse(argv[3+sampled])-int(particles || binary || active)
                                          : int(receiving);
        if (width < 1 || width > 32768 || cap > limit)
            throw std::invalid_argument("width or row cap out of range");
        const int indices = binary ? 2*width : width-active;
        if (first < int(receiving) || first >= indices)
            throw std::invalid_argument("site, rank or index out of range");
        const int stop = argc == 4+sampled ? first+1 : indices;
        if (hidden) idle(width, cap, first, stop, opt);
        else if (opt == "--routes") routes(width, cap, first+1, stop+1);
        else if (active) gates(width, cap, first+1, stop+1, opt != "--gates", opt == "--branches");
        else if (binary) paths(width, cap, first, stop);
        else if (sampled) profiles(width, step, cap, first, stop, opt);
        else if (opt == "--wall") wall(width, cap, first, stop);
        else if (particles) ranks(width, cap, first, stop, mode);
        else if (levels) measure<true>(width, cap, first, stop, split);
        else measure<false>(width, cap, first, stop);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
