// Packed layer clock for the canonical 12gt orbit. See layer-clock.md.
// g++ -O3 -std=c++17 layer_clock.cpp -o layer_clock
#include "layer_row.h"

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
