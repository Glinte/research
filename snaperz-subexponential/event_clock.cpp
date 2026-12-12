// First positive time with a mark in a prescribed tail, in either direction.
// g++ -O3 -std=c++17 event_clock.cpp -o event_clock
#include "layer_row.h"
#include <algorithm>
#include <limits>

using Word = std::vector<Width>;

struct Options {
    bool inverse=false, parity=false, capped=false;
    Width tail=1;
    U cap=0;
};

static bool native(const Word& x) {
    if (x.size()%2) return false;
    for (U j=1-x[0]%2; j<x.size(); j+=2) {
        Width a=x[j], b=j+1<x.size() ? x[j+1] : 0;
        if (a%2!=b%2 || (a && !(a%2))) return false;
    }
    return true;
}

static void sweep(Word& x) {
    for (U j=1; j<x.size(); ++j) {
        if (x[j-1]==1) {
            x[j-1]+=x[j];
            x[j]=0;
        } else if (x[j-1]>1) {
            --x[j-1];
            ++x[j];
        }
    }
}

// Read particle j (from zero) at delay (n-j)/2 for the packed row
// or n-1-j for the contact reflection. Particle zero stays at zero.
template<bool Reflect>
static Word diagonal(Word x) {
    Width n=Width(x.size());  // process() checks mass == width <= UINT32_MAX.
    Word pos(n);
    Width last=Reflect ? n-1 : n/2;
    for (Width t=0; t<=last; ++t) {
        if (t) sweep(x);
        Width j=0;
        for (Width i=0; i<n; ++i)
            for (Width k=0; k<x[i]; ++k,++j) {
                if constexpr (Reflect) {
                    if (n-1-j==t) ++pos[i];  // Return ordinary occupancies.
                } else if (j && (n-j)/2==t) pos[j]=i;
            }
    }
    return pos;
}

// Undo the delays by alternating inverse rank layers. Read before each round.
static Word restore(Word pos) {
    Width n=Width(pos.size());
    Word x(n);
    pos.push_back(n);
    for (Width t=0; t<=n/2; ++t) {
        for (Width j=0; j<n; ++j)
            if ((j ? (n-j)/2 : 0)==t) ++x[pos[j]];
        for (unsigned r : {n%2,1-n%2})
            for (U j=2-r; j<n; j+=2) {
                if (pos[j]==pos[j-1]+1) --pos[j];
                else if (pos[j]==pos[j-1] && pos[j]<pos[j+1]) ++pos[j];
            }
    }
    return x;
}

template<class T, bool Paired>
struct Event : Row<T> {
    using Row<T>::bits;
    using Row<T>::a;
    using Row<T>::b;
    using Row<T>::phase;
    Width n;
    Options opts;

    Event(const Word& x, std::size_t limbs, Options options)
        : Row<T>(Width(x.size()),limbs), n(Width(x.size())), opts(options) {
        std::fill(a.begin(),a.end(),0);
        std::fill(b.begin(),b.end(),0);
        Word pos=diagonal<false>(x);
        auto set=[&](U i) {
            ((i&1) ? b : a)[i/(2*bits)] |= T(1)<<((i/2)%bits);
        };
        if constexpr (Paired) {
            phase=((1-x[0]%2+n/2)%2) ^ opts.inverse;
            for (Width j=0; j<n/2; ++j) set(U(pos[2*j])+j+phase);
        } else {
            phase=false;
            U j=0;
            for (U i=0; i<2*bits*limbs; ++i) {
                if (j<n && pos[j]+j==i) ++j;
                if (j&1) set(i);
            }
        }
    }

    Word endpoint() const {
        Word pos;
        if constexpr (Paired) {
            U end=3*U(n/2);
            bool L=phase ^ opts.inverse;
            for (U s=0; s<=end-3; ++s) {
                if (!this->site(s,true)) continue;
                // Mark coordinates may exceed 32 bits. Decoded sites are below n.
                Width j=Width(pos.size()/2);
                pos.push_back(Width(s-j));
                bool split=(s%2!=L) && (s==end-3 || !this->site(s+1,true));
                pos.push_back(Width(s-j+split));
            }
        } else {
            unsigned prev=0;
            for (U s=0; s<2*U(n); ++s) {
                unsigned p=this->site(s,false);
                if (p!=prev) pos.push_back(Width(s-pos.size()));
                prev=p;
            }
        }
        if (pos.size()!=n) throw std::logic_error("wrong mark count");
        return restore(pos);
    }

    template<bool Terminal>
    bool hit() const {
        U k=Terminal ? 1 : opts.tail;
        if constexpr (Paired) {
            U last=3*U(n/2)-3;
            bool L=phase ^ opts.inverse;
            if (Terminal)
                return (last%2!=L) && this->site(last,true);
            U at=last+2-k;
            if (at && (at-1)%2!=L) --at;
            for (U s=at; s<=last; ++s)
                if (this->site(s,true)) return true;
        } else {
            if (n==1) return true;
            U end=2*U(n)-2;
            if (Terminal) return this->site(end-1,false)!=n%2;
            for (U s=end-k; s<end; ++s)
                if (this->site(s,false)!=n%2) return true;
        }
        return false;
    }

    enum Result { More, Hit, Silent, Reflected };

    template<bool One, bool Terminal, bool First, bool Arc>
    U batch(const Row<T>& start, U limit, bool beginning, Result& result, unsigned& debit) {
        U ticks=0;
        while (ticks<limit) {
            bool idle1, idle2;
            if constexpr (Paired) {
                // Only V can be idle. It is first in the inverse direction.
                bool idle=phase ? !this->template step<true,true,One>()
                                : !this->template step<true,false,One>();
                idle1=opts.inverse && idle;
                idle2=!opts.inverse && idle;
                phase=!phase;
            } else {
                idle1=!this->template step<false,First,One>();
                idle2=!this->template step<false,!First,One>();
            }
            ++ticks;
            if (hit<Terminal>()) {
                result=Hit;
                break;
            }
            if constexpr (Arc) {
                if (idle1 || idle2) {
                    // The reflection sends time zero to twice elapsed minus debit.
                    // Ignore a center at time zero on an inverse search.
                    debit=unsigned(idle1)+unsigned(opts.inverse);
                    if (!beginning || ticks>debit) {
                        result=Reflected;
                        break;
                    }
                }
            } else if (phase==start.phase && a[0]==start.a[0] && b[0]==start.b[0] &&
                       (One || (a==start.a && b==start.b))) {
                result=Silent;
                break;
            }
        }
        return ticks;
    }

    template<bool One, bool Terminal, bool Arc>
    void scan(const Word& initial) {
        Row<T> start=*this;
        Result result=More;
        Count total;
        unsigned debit=0;
        U left=opts.cap;
        bool first=!(n%2) ^ opts.inverse;
        bool beginning=true;
        while (result==More && (!opts.capped || left)) {
            U chunk=opts.capped ? std::min(left,Count::base) : Count::base;
            U ticks=first ? batch<One,Terminal,true,Arc>(start,chunk,beginning,result,debit)
                          : batch<One,Terminal,false,Arc>(start,chunk,beginning,result,debit);
            beginning=false;
            total.add(ticks);
            if (opts.capped) left-=ticks;
        }
        const char* status=result==More ? "cap" : result==Silent ? "silent" : "hit";
        bool reflected=result==Reflected;
        Word x=reflected ? diagonal<true>(initial) : endpoint();
        std::cout << "{\"status\":\"" << status << "\",\"steps\":"
                  << (reflected ? total.read(2,debit) : total.read());
        if (reflected) std::cout << ",\"scanned\":" << total.read();
        std::cout << ",\"method\":\"" << (Paired ? "paired" : "parity") << "\",\"row\":[";
        for (Width i=0; i<n; ++i) std::cout << (i ? "," : "") << x[i];
        std::cout << "]}\n";
    }

    template<bool One, bool Terminal>
    void solve(const Word& initial) {
        if (!opts.capped && hit<Terminal>()) scan<One,Terminal,true>(initial);
        else scan<One,Terminal,false>(initial);
    }
};

template<bool Paired, bool Terminal>
static void search(const Word& x, Options opts) {
    U size=Paired ? 3*(x.size()/2)/2 : x.size()+1;
    if (size<=64)
        return Event<U,Paired>(x,1,opts).template solve<true,Terminal>(x);
#if defined(__SIZEOF_INT128__) && !defined(LAYER_CLOCK_PORTABLE)
    if (size<=128)
        return Event<__uint128_t,Paired>(x,1,opts).template solve<true,Terminal>(x);
#endif
    Event<U,Paired>(x,(size+63)/64,opts).template solve<false,Terminal>(x);
}

static bool process(const std::string& line, Options opts) {
    Word x;
    U mass=0;
    std::istringstream input(line);
    for (std::string value; input>>value; ) {
        Width k;
        if (!parse(value.c_str(),k)) return false;
        x.push_back(k);
        mass+=k;
        if (mass<x.size() || mass>std::numeric_limits<Width>::max()) return false;
    }
    if (mass!=x.size() || mass<opts.tail) return false;
    if (!opts.parity && native(x)) {
        if (opts.tail==1) search<true,true>(x,opts);
        else search<true,false>(x,opts);
    } else {
        if (opts.tail==1) search<false,true>(x,opts);
        else search<false,false>(x,opts);
    }
    return true;
}

int main(int argc, char **argv) {
    Options opts;
    for (int i=1; i<argc; ++i) {
        std::string arg=argv[i];
        if (arg=="--inverse") opts.inverse=true;
        else if (arg=="--parity") opts.parity=true;
        else if (arg=="--cap" && i+1<argc && parse(argv[i+1],opts.cap)) {
            ++i;
            opts.capped=true;
        } else if (arg=="--tail" && i+1<argc && parse(argv[i+1],opts.tail) && opts.tail)
            ++i;
        else {
            std::cerr << "usage: event_clock [--inverse] [--parity] [--tail K] [--cap T]\n";
            return 2;
        }
    }
    std::string line;
    while (std::getline(std::cin,line)) {
        if (!process(line,opts)) {
            std::cerr << "expected a Catalan row of width at least the tail size\n";
            return 2;
        }
    }
    return 0;
}
