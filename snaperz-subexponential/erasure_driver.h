// Shared finite queue and prefix replay for the deletion-record counters.
#pragma once

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace snaperz_erasure {
using Index = std::uint32_t;
constexpr int max_forward = 31, max_inverse = 13;
constexpr int limit = max_forward + max_inverse;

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
} // namespace snaperz_erasure
