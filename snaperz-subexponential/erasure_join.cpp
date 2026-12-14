// Exact silence polynomials with a forward record table and a short inverse side.
// Build with g++ -O3 -std=c++17 erasure_join.cpp -o /tmp/erasure_join
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
using Index = std::uint32_t;
using Wide = std::int64_t;
constexpr int max_forward = 31, max_inverse = 13;
constexpr int limit = max_forward + max_inverse;
using Polynomial = std::array<Wide, limit+1>;
constexpr Index none = std::numeric_limits<Index>::max();

struct Row {
    int size = 0;
    unsigned char a[limit+1]{};

    // Apply one arrival followed by a sweep and terminal deletion.
    bool step(const Row& old, int bit) {
        size = old.size + bit;
        if (!size) return false;
        int left = bit ? 1 : old.a[0];
        for (int i = 1; i < size; ++i) {
            int right = old.a[i-bit];
            if (left == 1) {
                a[i-1] = right+1;
                left = 0;
            } else {
                a[i-1] = left - (left != 0);
                left = right + (left != 0);
            }
        }
        if (left) {
            --size;
            return true;
        }
        a[size-1] = 0;
        return false;
    }

    int first(int k) const {
        if (size < 0 || size > max_inverse) throw std::logic_error("inverse window");
        if (!size) return k;
        Row x = *this;
        for (int t = 0; t < k; ++t) {
            if (x.a[size-1]) return t;
            for (int i = size-2; i >= 0; --i) {
                if (!x.a[i]) continue;
                if (x.a[i+1]) {
                    ++x.a[i];
                    --x.a[i+1];
                } else {
                    x.a[i+1] = x.a[i]-1;
                    x.a[i] = 1;
                }
            }
        }
        return k;
    }

    Row tail() const {
        int i = 0, balance = 0;
        do balance += a[i++]-1; while (balance);
        Row y;
        y.size = size-i;
        std::copy(a+i, a+size, y.a);
        return y;
    }
};

// Share driven queue prefixes between consecutive words in sorted order.
struct Driver {
    Row rows[max_forward+1];
    Index previous = 0, output = 0;
    int depth = 0;

    explicit Driver(const Row& x) { rows[0] = x; }

    Index drive(Index w, int h, bool stop) {
        if (w != previous)
            depth = std::min(depth, h-(32-__builtin_clz(w ^ previous)));
        previous = w;
        output &= ~((Index{1} << (h-depth))-1);
        while (depth < h) {
            int j = h-depth-1;
            bool b = rows[depth+1].step(rows[depth], (w >> j) & 1);
            ++depth;
            if (b) {
                output |= Index{1} << j;
                if (stop) break;
            }
        }
        return output;
    }
};

struct Entry { Index word, offset; };

struct Table {
    int h = 0;
    std::vector<Entry> list;
    // Each polynomial is one header (first degree, count) and a dense
    // slice excluding both its leading and trailing zeros.
    std::vector<std::int32_t> data;

    void store(Index word, const Polynomial& q) {
        int i = 0, j = h;
        while (i <= j && !q[i]) ++i;
        if (i > j) return;
        while (!q[j]) --j;
        if (list.size() >= none || data.size() >= none)
            throw std::overflow_error("table index");
        list.push_back({word, static_cast<Index>(data.size())});
        data.push_back(64*i + j-i+1);
        for (; i <= j; ++i) {
            if (q[i] > INT32_MAX || q[i] < INT32_MIN)
                throw std::overflow_error("stored coefficient");
            data.push_back(static_cast<std::int32_t>(q[i]));
        }
    }

    void add(Polynomial& out, const Entry& e, int shift, int sign) const {
        const auto *p = data.data()+e.offset;
        int tag = *p++;
        Wide *start = out.data() + shift + tag/64;
        for (int i = 0; i < tag%64; ++i)
            if (__builtin_add_overflow(start[i], Wide(sign)*p[i], &start[i]))
                throw std::overflow_error("coefficient sum");
    }

    Table next() const {
        Table dst;
        dst.h = h+1;
        dst.list.reserve(2*list.size());
        dst.data.reserve(2*data.size());
        std::vector<Index> head(list.size(), none), link(list.size());
        Row singleton;
        singleton.size = singleton.a[0] = 1;
        Driver driver(singleton);
        // Every inserted record is feasible, hence already has a slot.
        int skip = std::max(0, h-16);
        std::vector<Index> bucket((1u << (h-skip))+1);
        for (Index i = 0; i < list.size(); ++i)
            ++bucket[1+(list[i].word >> skip)];
        for (size_t j = 1; j < bucket.size(); ++j)
            bucket[j] += bucket[j-1];
        for (Index i = 0; i < list.size(); ++i) {
            Index w = driver.drive(list[i].word, h, false);
            Index b = w >> skip;
            auto p = std::lower_bound(list.begin()+bucket[b], list.begin()+bucket[b+1],
                                      w, [](Entry e, Index v) { return e.word < v; });
            if (p == list.end() || p->word != w)
                throw std::logic_error("missing insertion image");
            Index target = p-list.begin();
            link[i] = head[target];
            head[target] = i;
        }
        for (Index i = 0; i < list.size(); ++i) {
            Polynomial q{};
            add(q, list[i], 0, 1);
            for (Index j = head[i]; j != none; j = link[j])
                add(q, list[j], 1, -1);
            dst.store(list[i].word, q);
        }
        for (auto e : list) {
            Polynomial q{};
            add(q, e, 1, 1);
            dst.store(e.word | (1u << h), q);
        }
        return dst;
    }

    void survivors(Polynomial& out, const Row& x, int sign) const {
        Driver driver(x);
        auto p = list.begin();
        while (p != list.end()) {
            if (!driver.drive(p->word, h, true)) {
                add(out, *p, x.size, sign);
                ++p;
            } else {
                // All records with this prefix have already failed.
                int shift = h-driver.depth;
                Index last = p->word | ((1u << shift)-1);
                do ++p; while (p != list.end() && p->word <= last);
            }
        }
    }
};

struct Join {
    const Table& table;
    int k;
    Polynomial change[max_inverse+1]{};

    void enumerate(Row& x, int i, int left) {
        if (i < x.size) {
            for (int a = std::max(0, left-(x.size-i-1)); a <= left; ++a) {
                x.a[i] = a;
                enumerate(x, i+1, left-a);
            }
            return;
        }
        int a = x.first(k), b = x.tail().first(k);
        if (a == b) return;
        if (a < k) table.survivors(change[a+1], x, -1);
        if (b < k) table.survivors(change[b+1], x, 1);
    }
};

void show(int h, const Polynomial& q) {
    std::cout << h;
    for (int i = 0; i <= h; ++i) std::cout << ',' << q[i];
    std::cout << std::endl;
}

int parameter(const char *arg) {
    int value;
    std::string_view word(arg);
    auto end = word.data()+word.size();
    auto r = std::from_chars(word.data(), end, value);
    return r.ec == std::errc{} && r.ptr == end ? value : -1;
}
} // namespace

int main(int argc, char **argv) {
    int h = argc > 1 ? parameter(argv[1]) : -1;
    int k = argc > 2 ? parameter(argv[2]) : -1;
    if (argc != 3 || h < 0 || h > max_forward || k < 0 || k > max_inverse) {
        std::cerr << "usage: erasure_join FORWARD(0..31) INVERSE(0..13)\n";
        return 2;
    }
    Table table;
    table.store(0, Polynomial{1});
    Polynomial q;
    for (;;) {
        q = {};
        table.add(q, table.list.front(), 0, 1);
        show(table.h, q);
        if (table.h == h) break;
        table = table.next();
    }
    Join join{table, k};
    Row x;
    for (x.size = 1; x.size <= k; ++x.size)
        join.enumerate(x, 0, x.size);
    for (int j = 1; j <= k; ++j) {
        for (int i = 0; i <= h+j; ++i)
            if (__builtin_add_overflow(q[i], join.change[j][i], &q[i]))
                throw std::overflow_error("joined coefficient");
        show(h+j, q);
    }
}
