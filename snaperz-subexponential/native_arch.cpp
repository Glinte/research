// Fixed-p transfer for the two native sectors. See native-arch.md.
// g++ -O3 -std=c++17 native_arch.cpp -o /tmp/native-arch
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <limits>
#include <string>

using Key = std::uint64_t;
using Id = std::uint32_t;

// Encode the phase at the left of the word in its low bit. Then from
// left to right J=0, U=1, D=2, with each letter occupying two bits.
struct NativeWindows {
    int width;
    std::unordered_map<Key,Id> index;
    std::vector<Key> words;
    std::vector<std::vector<Id>> pred;

    Id add(Key w) {
        auto [it, fresh] = index.emplace(w, words.size());
        if (fresh) {
            words.push_back(w);
            pred.emplace_back();
        }
        return it->second;
    }

    void extend(Id i, Key input, int t, int c, int a, int parity, Key out) {
        for (; t < width; ++t) {
            int m = input & 3;
            input >>= 2;
            if (c < a || (m == 2 && c == a) || (!m && c != a)) return;
            c += (m == 1) - (m == 2);
            int g = c - a;
            if (g == 1 && a) return;
            if (g == 1 || (g >= 2 && a)) {
                if (!parity) return;
                out |= Key(1) << (2*t+1);
                --c;
            } else {
                if (parity)
                    extend(i, input, t+1, c+1, 1, 1, out | (Key(2) << (2*t+1)));
                parity ^= 1;
            }
            a = 0;
        }
        Id j = add(out);
        if (pred[j].empty() || pred[j].back() != i) pred[j].push_back(i);
    }
    explicit NativeWindows(int m): width(m) {
        // Start on a DU or JJ block of particle two, or one tick inside it.
        for (int s = 0; s <= 1; ++s) {
            int k = (m+s+1)/2;
            for (int z = 0; z < (1 << k); ++z) {
                Key w = 0;
                for (int j = 0; j < k; ++j)
                    if ((z >> j) & 1) w |= Key(6) << (4*j);
                w = (w >> (2*s)) & ((Key(1) << (2*m))-1);
                add((w << 1) | (s == 0 || (z & 1)));
            }
        }
        for (Id i = 0; i < words.size(); ++i) {
            Key w = words[i];
            int top = 2*m+4;
            for (int j = 0; j < m; ++j) {
                if (!((w >> (2*j+1)) & 3)) {
                    top = 2*j+1;
                    break;
                }
            }
            for (int c = 0; c <= top; ++c) {
                int parity = (c ^ w) & 1;
                for (int a = 0; a <= parity; ++a)
                    extend(i, w >> 1, 0, c, a, parity, parity);
            }
        }
    }
    std::vector<Key> useful() const {
        std::vector<bool> seen(words.size());
        std::vector<Id> todo;
        auto take = [&](Id i) {
            if (!seen[i]) { seen[i] = true; todo.push_back(i); }
        };
        Key mask = ((Key(1) << (2*width))-1)/3;
        for (Id i = 0; i < words.size(); ++i) {
            Key w = words[i] >> 1;
            if (((w | (w >> 1)) & mask) == mask) take(i);
        }
        for (Id i = 0; i < todo.size(); ++i)
            for (Id j : pred[todo[i]]) take(j);
        std::vector<Key> result;
        for (Id i : todo) result.push_back(words[i]);
        return result;
    }
};
struct Filter {
    static constexpr int width = 14;
    static constexpr int base = 4782969;  // 3^14
    std::array<std::vector<unsigned char>, width+1> ok;

    Filter() {
        int n = 1;
        for (auto &row : ok) {
            row.resize(n);
            n *= 3;
        }
        for (Key w : NativeWindows(width).useful()) {
            int parity = w & 1;
            w >>= 1;
            int k = 0;
            for (int i = 1; i <= width; ++i) {
                int c = w & 3;
                parity ^= !c;
                k = 3*k+c;
                ok[i][k] |= 1 << parity;
                w >>= 2;
            }
        }
    }

    bool accept(int len, int parity, int k) const {
        return ok[std::min(len, width)][k] & (1 << parity);
    }
};

struct Word {
    Key up, down;

    bool operator==(Word b) const { return up == b.up && down == b.down; }
    int letter(int i) const {
        return int((up >> i) & 1) + 2*int((down >> i) & 1);
    }
};

struct Search {
    static constexpr Id missing = std::numeric_limits<Id>::max();
    int p;
    const Filter &filter;
    Key mask;
    std::vector<Word> words;
    std::vector<Id> edges, table, offset;

    Id slot(Word w) const {
        Key z = w.up*0x9E3779B97F4A7C15ull + w.down*0xbce83d4a0f8593fbull;
        z ^= z >> 23;
        z *= 0xde5fb9d2630458e9ull;
        z ^= z >> 29;
        Id i = z & (table.size()-1);
        while (table[i] && !(words[table[i]-1] == w)) i = (i+1) & (table.size()-1);
        return i;
    }

    Key rotate(Key w, int t) const {
        return t ? (w >> t) | ((w << (p-t)) & mask) : w;
    }

    bool valid(Word w) const {
        int k = 0, parity = 1;
        for (int t = 0; t < p+Filter::width-1; ++t) {
            int c = w.letter(t % p);
            parity ^= !c;
            k = (3*k+c) % Filter::base;
            if (!filter.accept(t+1, parity, k)) return false;
        }
        return true;
    }

    Id add(Word w, Key contacts) {
        Word best{~Key(0), ~Key(0)};
        while (contacts) {
            int t = __builtin_ctzll(contacts);
            contacts &= contacts-1;
            Word v{rotate(w.up, t), rotate(w.down, t)};
            if (v.up < best.up || (v.up == best.up && v.down < best.down)) best = v;
        }
        if (!valid(best)) return missing;
        Id i = slot(best);
        if (table[i]) return table[i]-1;
        table[i] = words.size()+1;
        words.push_back(best);
        if (3*words.size() > 2*table.size()) {
            if (table.size() >= (1u << 30)) throw std::overflow_error("table");
            table.assign(2*table.size(), 0);
            Id j = 0;
            for (auto v : words) table[slot(v)] = ++j;
        }
        return words.size()-1;
    }

    void clocks(int remaining, Key u) {
        if (!remaining) {
            add({u, (u >> 1) | ((u & 1) << (p-1))}, u);
            return;
        }
        // The U ticks relative to a four-one boundary are 0, 2, 6, 8.
        for (int a = 14; a <= remaining; a += 2)
            clocks(remaining-a, (u ? u << a : 0) | 325u);
    }

    void seeds() {
        Key ones = mask & 0x5555555555555555ull;
        add({ones, mask ^ ones}, ones);
        if (p % 6 == 0) {
            Key u = 0;
            for (int i = 0; i < p; i += 6) u |= Key(5) << i;
            add({u, (u >> 1) | (Key(1) << (p-1))}, u);
        }
        clocks(p, 0);
    }

    int h[65], k0, a0;
    Key suffix[65][2];

    // Bit k permits target height k in the indicated split state.
    bool make_suffix(Word w) {
        suffix[p][a0] = Key(1) << k0;
        suffix[p][1-a0] = 0;
        Key a = suffix[p][0], b = suffix[p][1];
        for (int i = p-1; i >= 0; --i) {
            Key active = i&1 ? 0x5555555555555555ull : 0xaaaaaaaaaaaaaaaaull;
            Key jump = active & (a >> 1);
            Key hold = (a | (active & (b << 1))) & ~Key(3);
            Key m = Key(1) << h[i];
            if ((w.up >> i) & 1) {
                a = (jump & (m << 2)) | (hold & ((m << 2)-1));
                b = jump & ((m << 1)-1);
            } else if ((w.down >> i) & 1) {
                a = (jump & m) | (hold & (m-1)) | (hold & (m << 1));
                b = (hold & m) | (jump & ((m >> 1)-1));
            } else {
                a = hold & (m << 2);
                b = hold & active & (m << 1);
            }
            suffix[i][0] = a;
            suffix[i][1] = b;
            if (!(a | b)) return false;
        }
        return suffix[0][a0] & (Key(1) << k0);
    }

    void visit(int i, int k, int a, Word w, Word v, Key contacts, int r) {
        for (; i < p; ++i) {
            int gap = h[i]+2-k-a;
            Key bit = Key(1) << i;
            int inc = bool(w.up & bit) - bool(w.down & bit);
            if (gap < 0 || (!gap && inc < 0) || (gap && !inc)) return;
            int g = gap + inc;
            if (g == 1 && a) return;
            if (g == 1 || (g >= 2 && a)) {
                if (!((i+k) & 1)) return;
                v.up |= bit;
                ++k;
                r = (3*r+1) % Filter::base;
            } else {
                if (k == 1) return;
                if ((i+k) & 1) {
                    auto next = contacts;
                    if (k == 2) next |= Key(1) << (i+1 == p ? 0 : i+1);
                    int s = (3*r+2) % Filter::base;
                    if ((suffix[i+1][1] & (Key(1) << (k-1))) && filter.accept(i+1, 1, s))
                        visit(i+1, k-1, 1, w, {v.up, v.down | bit}, next, s);
                }
                r = (3*r) % Filter::base;
            }
            a = 0;
            if (!(suffix[i+1][0] & (Key(1) << k)) ||
                !filter.accept(i+1, (i+1+k) & 1, r)) return;
        }
        if (k == k0 && a == a0 && contacts) {
            Id id = add(v, contacts);
            if (id != missing) {
                if (edges.size() == missing) throw std::overflow_error("edges");
                edges.push_back(id);
            }
        }
    }

    Search(int period, const Filter &f)
        : p(period), filter(f), mask(~Key(0) >> (64-p)), table(1024, 0) {}

    void run() {
        seeds();
        const auto initial = words.size();
        for (Id i = 0; i < words.size(); ++i) {
            offset.push_back(edges.size());
            auto w = words[i];
            if ((w.up | w.down) == mask) continue;
            h[0] = 1;
            for (int t = 0; t < p; ++t) {
                Key bit = Key(1) << t;
                h[t+1] = h[t] + bool(w.up & bit) - bool(w.down & bit);
            }
            for (k0 = 1; k0 <= 3; ++k0) {
                a0 = k0 == 1;
                if (make_suffix(w)) visit(0, k0, a0, w, {}, 0, 0);
            }
        }
        offset.push_back(edges.size());
        std::vector<Id>().swap(table);
        Id n = words.size();
        std::vector<Id> start(n+1), rev(edges.size());
        for (auto j : edges) ++start[j];
        for (Id i = 1; i <= n; ++i) start[i] += start[i-1];
        for (Id i = 0; i < n; ++i)
            for (Id j = offset[i]; j < offset[i+1]; ++j) rev[--start[edges[j]]] = i;
        std::vector<Id> good;
        std::vector<bool> seen(n);
        auto take = [&](Id i) {
            if (!seen[i]) { good.push_back(i); seen[i] = true; }
        };
        for (Id i = 0; i < n; ++i)
            if ((words[i].up | words[i].down) == mask) take(i);
        for (Id i = 0; i < good.size(); ++i) {
            Id v = good[i];
            for (Id j = start[v]; j < start[v+1]; ++j) take(rev[j]);
        }
        std::cout << p << " " << n+1 << " " << edges.size()+initial << " "
                  << good.size()+1 << "\n" << std::string(p, 'F') << "\n";
        for (Id i : good) {
            for (int t = 0; t < p; ++t) std::cout << "JUD"[words[i].letter(t)];
            std::cout << "\n";
        }
        std::cout.flush();
    }
};

int main(int argc, char **argv) {
    std::vector<int> periods;
    for (int i = 1; i < argc; ++i) {
        std::string s(argv[i]);
        int p = std::stoi(s);
        if (s != std::to_string(p) || p < 2 || p > 64 || p % 2) return 1;
        periods.push_back(p);
    }
    const Filter filter;
    for (int p : periods) Search(p, filter).run();
}
