// Count terminal visits and 4000 phases by the ordinary inverse Dyck sweep.
// g++ -O3 -std=c++17 prefix_lift_audit.cpp -o /tmp/prefix-lift-audit
#include <charconv>
#include <cstdint>
#include <iostream>
#include <string_view>

namespace {
using Word = std::uint64_t;
using Wide = __uint128_t;

struct Row {
    Word low, mid, high;
};

Row root(unsigned n) {
    Word limb[3]{};
    for (unsigned j=n; j<2*n; ++j) limb[j/64] |= Word(1) << (j%64);
    return {limb[0],limb[1],limb[2]};
}

Row previous(Row a) {
    // Three-limb version of mass_kernel_tape.inverse_bits.
    Word i = (a.low<<1) & ~a.low;
    Word j = ((a.mid<<1) | (a.low>>63)) & ~a.mid;
    Word k = ((a.high<<1) | (a.mid>>63)) & ~a.high;
    Wide s = Wide(a.low) + (i<<1);
    Wide t = Wide(a.mid) + ((j<<1) | (i>>63)) + (s>>64);
    Word u = a.high + ((k<<1) | (j>>63)) + Word(t>>64);
    Word b = a.low^Word(s), c = a.mid^Word(t), d = a.high^u;
    Word l = (a.low>>1) | (a.mid<<63);
    Word m = (a.mid>>1) | (a.high<<63);
    Word r = a.high>>1;
    Word x = (a.low&l) | (((b>>1) | (c<<63)) & ~l);
    Word y = (a.mid&m) | (((c>>1) | (d<<63)) & ~m);
    Word z = (a.high&r) | ((d>>1) & ~r);
    return {(x>>1) | (y<<63), (y>>1) | (z<<63), z>>1};
}

template<class T>
bool parse(std::string_view arg, T& out) {
    auto end = arg.data()+arg.size();
    auto result = std::from_chars(arg.data(), end, out);
    return result.ec == std::errc{} && result.ptr == end;
}
}

int main(int argc, char** argv) {
    unsigned n;
    Word limit;
    if (argc != 3 || !parse(argv[1],n) || n < 4 || n > 94 || n%2 ||
        !parse(argv[2],limit) || !limit) {
        std::cerr << "usage: prefix-lift-audit EVEN_WIDTH_4_TO_94 MAX_SWEEPS\n";
        return 2;
    }
    Row initial = root(n), x = initial;
    Word p=0, visits=0, fours=0;
    do {
        if (p == limit) {
            std::cerr << "no return through " << limit << " sweeps\n";
            return 1;
        }
        visits += (x.low>>1)&1;
        fours += (x.low&255) == 240;
        x = previous(x);
        ++p;
    } while (x.low != initial.low || x.mid != initial.mid || x.high != initial.high);
    std::cout << n << ',' << p << ',' << visits << ',' << fours << '\n';
    return 0;
}
