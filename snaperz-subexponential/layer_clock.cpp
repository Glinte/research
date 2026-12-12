// Packed layer clock for the canonical 12gt orbit. See layer-clock.md.
// g++ -O3 -std=c++17 layer_clock.cpp -o layer_clock
#include <charconv>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using Width = std::uint32_t;

// The hot loop counts at most a billion rows at once. The total is unbounded.
struct Count {
    static constexpr U base = 1000000000;
    std::vector<U> digits{0};

    void add(U extra) {
        for (auto& d : digits) {
            U s = d + extra;
            d = s % base;
            extra = s / base;
            if (!extra) return;
        }
        if (extra) digits.push_back(extra);
    }

    std::string read(unsigned scale = 1, Width subtract = 0) const {
        auto z = digits;
        // |carry| stays below 2^33. Use floor division in a borrow.
        std::int64_t carry = -std::int64_t(subtract);
        for (auto& d : z) {
            std::int64_t s = std::int64_t(scale*d) + carry;
            std::int64_t r = s % std::int64_t(base);
            if (r < 0) r += base;
            carry = (s-r) / std::int64_t(base);
            d = U(r);
        }
        if (carry < 0) throw std::logic_error("negative clock");
        if (carry) z.push_back(U(carry));
        while (z.size()>1 && !z.back()) z.pop_back();
        std::ostringstream s;
        s << z.back() << std::setfill('0');
        for (std::size_t i=z.size()-1; i; --i) s << std::setw(9) << z[i-1];
        return s.str();
    }
};

// For odd n, a,b are the two parity planes. For even n, a and b are
// respectively the left and right sites of the current disjoint bonds.
template<class T>
struct Row {
    static constexpr unsigned bits = 8*sizeof(T);
    std::vector<T> a,b;
    bool phase;

    Row(Width n, std::size_t limbs)
        : a(limbs), b(limbs), phase(n%2 == 0 && n%4 == 0) {
        if (n%2) {
            for (auto& x : a) x = ~T(0);
            for (std::size_t i=n/2; i<bits*limbs; ++i)
                b[i/bits] |= T(1) << (i%bits);
        } else {
            for (std::size_t i=0; i<n/2; ++i) {
                std::size_t j = i+phase;
                ((j&1) ? b : a)[j/(2*bits)] |= T(1) << ((j/2)%bits);
            }
        }
    }

    unsigned site(std::size_t j, bool paired) const {
        if (paired) j += phase;
        return unsigned(((j&1) ? b : a)[j/(2*bits)] >> ((j/2)%bits)) & 1;
    }

    template<bool Paired, bool Second, bool One>
    bool step() {
        const std::size_t count = One ? 1 : a.size();
        T prev_a=0, prev_b=0, changed=0;
        for (std::size_t i=0; i<count; ++i) {
            T l=a[i], r=b[i];
            if constexpr (Paired) {
                T active = l|r;
                T h = (l^r) & ((active<<1) | prev_a);
                changed |= h;
                prev_a = active >> (bits-1);
                if constexpr (!Second) {
                    a[i] = ((r^h)<<1) | prev_b;
                    b[i] = l^h;
                    prev_b = (r^h) >> (bits-1);
                } else {
                    a[i] = r^h;
                    b[i] = (l^h)>>1;
                    if (i) b[i-1] |= (l^h)<<(bits-1);
                }
            } else {
                T al = (l<<1)|prev_a;
                T bl = (r<<1)|prev_b;
                T ar = (l>>1) | (i+1<count ? a[i+1]<<(bits-1) : 0);
                T he = Second ? bl & ~(al|r) : al & r & ~bl;
                T ho = Second ? l & ~(bl|ar) : bl & ar & ~l;
                changed |= he|ho;
                a[i] = l^he;
                b[i] = r^ho;
                prev_a = l>>(bits-1);
                prev_b = r>>(bits-1);
            }
        }
        return changed != 0;
    }

    // Stop on the first idle row, including that row in the count.
    template<bool Paired, bool One>
    U batch(U limit, bool& done) {
        U t=0;
        if (phase && limit) {
            done = !step<Paired,true,One>();
            phase = false;
            if (done) return 1;
            ++t;
        }
        while (t+2<=limit) {
            if (!step<Paired,false,One>()) {
                done = phase = true;
                return t+1;
            }
            if (!step<Paired,true,One>()) {
                done = true;
                return t+2;
            }
            t += 2;
        }
        if (t<limit) {
            done = !step<Paired,false,One>();
            phase = true;
        }
        return limit;
    }
};

template<class T, bool Paired, bool One>
void solve(Width n, std::size_t limbs, bool capped, U cap) {
    Row<T> w(n,limbs);
    Count rows;
    bool done=false;
    while (!done && (!capped || cap)) {
        U chunk = capped && cap<Count::base ? cap : Count::base;
        U ticks = w.template batch<Paired,One>(chunk,done);
        rows.add(ticks);
        if (capped) cap -= ticks;
    }
    std::cout << "{\"n\":" << n << ",\"rows\":" << rows.read()
              << ",\"done\":" << (done ? "true" : "false");
    if (done) {
        unsigned eps;
        if constexpr (Paired)
            eps = (rows.digits[0]&1) && w.site(3*U(n/2)-3,true);
        else
            eps = !(rows.digits[0]&1) && n>1 &&
                (w.site(2*U(n)-2,false) ^ w.site(2*U(n)-3,false));
        unsigned scale = Paired ? 2 : 1;
        std::cout << ",\"period\":" << rows.read(scale)
                  << ",\"epsilon\":" << eps
                  << ",\"pulses\":" << rows.read(scale*(1+eps), n-1);
    } else {
        std::cout << ",\"row\":\"";
        std::size_t size = Paired ? 3*U(n/2)-2 : 2*U(n);
        for (std::size_t i=0; i<size; ++i) std::cout << w.site(i,Paired);
        std::cout << '"';
    }
    std::cout << "}\n";
}

template<bool Paired>
void count(Width n, bool capped, U cap) {
    U size = Paired ? 3*U(n/2)/2 : U(n)+1;
    if (size<=64) return solve<U,Paired,true>(n,1,capped,cap);
#if defined(__SIZEOF_INT128__) && !defined(LAYER_CLOCK_PORTABLE)
    if (size<=128) return solve<__uint128_t,Paired,true>(n,1,capped,cap);
#endif
    solve<U,Paired,false>(n,(size+63)/64,capped,cap);
}

template<class T>
bool parse(const char *arg, T& out) {
    auto end = arg + std::char_traits<char>::length(arg);
    auto r = std::from_chars(arg,end,out);
    return r.ec == std::errc() && r.ptr == end;
}

int main(int argc, char **argv) {
    Width n=0;
    U cap=0;
    if (argc<2 || argc>3 || !parse(argv[1],n) || !n ||
        (argc==3 && !parse(argv[2],cap))) {
        std::cerr << "usage: layer_clock width [maximum-rows]\n";
        return 2;
    }
    if (n%2) count<false>(n,argc==3,cap);
    else count<true>(n,argc==3,cap);
    return 0;
}
