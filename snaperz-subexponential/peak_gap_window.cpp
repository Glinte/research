// Lower bounds from a finite horizon for activating every zero.
// Build with g++ -O3 -std=c++17 peak_gap_window.cpp -o /tmp/peak_gap_window
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using std::array;
using std::vector;
using Weight = std::uint64_t;

void check(bool valid) {
    if (!valid) throw std::runtime_error("certificate check failed");
}

struct Guard {
    // At horizon h the alphabet consists of 0 through h+1.
    int alphabet = 2;
    vector<int> table{0, 0}, accept{0};

    int next(int s, int a) const {
        return table[alphabet*s + std::min(a, alphabet-1)];
    }

    void lift() {
        int base = alphabet+1;
        vector<array<int,3>> pending;
        vector<int> index(accept.size()*3*base, -1), label, edge;
        auto add = [&](int s, int a, int p) {
            // If a>0, p is a bit. Otherwise 0<=p<base.
            int &i = index[(3*s+(a ? 1+p : 0))*base+(a ? a : p)];
            if (i<0) {
                i = int(pending.size());
                pending.push_back({s,a,p});
            }
            return i;
        };
        add(0,0,0);
        for (int i=0; i<int(pending.size()); ++i) {
            auto [s,a,p] = pending[i];
            int zero = next(s,p), positive = next(s,p+a);
            label.push_back(a>=2 || accept[zero]);
            edge.push_back(add(zero,0,std::max(a-1,0)));
            for (int b=1; b<base; ++b) edge.push_back(add(positive,b,!a));
        }

        // Refine by output and the classes of all successors.
        vector<int> cls=label, refined(cls), representative(cls.size());
        int count=2;
        while (true) {
            int total=0;
            std::unordered_map<Weight,int> index_by_hash;
            for (int i=0; i<int(cls.size()); ++i) {
                Weight hash=label[i];
                for (int a=0; a<base; ++a)
                    hash = hash*1000000007 + cls[edge[base*i+a]];
                auto [it,inserted]=index_by_hash.emplace(hash,i);
                int j=it->second;
                if (inserted) {
                    representative[total]=i;
                    refined[i]=total++;
                } else {
                    // A hash collision across different signatures aborts.
                    check(label[j]==label[i]);
                    for (int a=0; a<base; ++a)
                        check(cls[edge[base*i+a]]==cls[edge[base*j+a]]);
                    refined[i]=refined[j];
                }
            }
            cls.swap(refined);
            if (total==count) break;
            check(total>count);
            count=total;
        }
        check(cls[0]==0);
        alphabet=base;
        table.clear();
        accept.clear();
        for (int i=0; i<count; ++i) {
            int j=representative[i];
            accept.push_back(label[j]);
            for (int a=0; a<base; ++a) table.push_back(cls[edge[base*j+a]]);
        }
    }

    void control(vector<int> word={}, int state=0) const {
        // Compare with literal inverse gates, including large input symbols.
        auto row=word;
        row.push_back(0);
        bool activated=false;
        for (int t=0; t<alphabet-2 && !activated; ++t) {
            for (int i=int(word.size())-1; i>=0; --i) {
                if (!row[i]) continue;
                if (row[i+1]) {
                    ++row[i];
                    --row[i+1];
                } else {
                    row[i+1]=row[i]-1;
                    row[i]=1;
                }
            }
            activated=row.back()!=0;
        }
        check(activated==bool(accept[state]));
        if (word.size()<6) {
            for (int a : {0,1,2,3,4,50}) {
                word.push_back(a);
                control(word,next(state,a));
                word.pop_back();
            }
        }
    }

    void prove(bool balanced, Weight numerator) const {
        const int n=int(accept.size()), inf=100000000;
        vector<int> d(n,inf), tail(n,inf);
        if (balanced) {
            // Minimum surplus from the initial state.
            d[0]=0;
            for (bool changed=true; changed;) {
                changed=false;
                for (int i=0; i<n; ++i) if (d[i]<inf) {
                    for (int a=!accept[i]; a<alphabet; ++a) {
                        int j=next(i,a);
                        if (d[j]>d[i]+a-1) {
                            d[j]=d[i]+a-1;
                            check(d[j]>=0);
                            changed=true;
                        }
                    }
                }
            }
            // Shortest completion to balance using tight edges.
            for (int i=0; i<n; ++i) if (d[i]==0) tail[i]=0;
            for (bool changed=true; changed;) {
                changed=false;
                for (int i=0; i<n; ++i) if (d[i]<inf) {
                    for (int a=!accept[i]; a<alphabet; ++a) {
                        int j=next(i,a);
                        if (d[j]==d[i]+a-1 && tail[i]>tail[j]+1) {
                            tail[i]=tail[j]+1;
                            changed=true;
                        }
                    }
                }
            }
        } else {
            std::fill(tail.begin(),tail.end(),0);
        }

        int kept=0, finish=0;
        check(tail[0]==0);
        vector<Weight> value(n,0), update(n,0);
        for (int i=0; i<n; ++i) if (tail[i]<inf) {
            ++kept;
            finish=std::max(finish,tail[i]);
            value[i]=100000000;
        }
        constexpr Weight limit=100000000000000ULL;
        check(alphabet<=30 && numerator>1000);
        for (int step=1; step<=200; ++step) {
            bool valid=true;
            for (int i=0; i<n; ++i) if (tail[i]<inf) {
                Weight v=0;
                for (int a=alphabet-1; a>=1; --a) {
                    int j=next(i,a);
                    if (!balanced || d[j]==d[i]+a-1) v+=value[j];
                    if (!balanced) v=1000*v/numerator;
                }
                int j=next(i,0);
                if (accept[i] && (!balanced || d[j]==d[i]-1)) v+=value[j];
                if (balanced) v=1000*v/numerator;
                check(v>0 && v<limit);
                update[i]=v;
                valid=valid && (v>=value[i]);
            }
            if (valid) {
                std::cout << (balanced ? "balanced" : "basin") << " "
                          << numerator << "/1000 verified on " << kept
                          << " states, max tail " << finish
                          << ", iteration " << step << "\n";
                return;
            }
            value.swap(update);
        }
        check(false);
    }
};

int main() {
    Guard guard;
    guard.control();
    for (int h=1; h<=16; ++h) {
        guard.lift();
        guard.control();
    }
    guard.prove(false,3003);
    guard.prove(true,2470);
}
