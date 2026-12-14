# A density bound for positive births in both orientations

Take the inverse packed lap of width n and period p. Use the
[positive birth tags](rank-birth-positive.md) \(B_i(t)\) at
sites \(1\le i<n\). Let \(N(I)\) count all positive tags in an
integer interval I, using periodic continuation. The full lap
obeys
\[
        N([0,p))\le np/\lambda,\qquad
        \lambda=\begin{cases}
            10 &\text{at any width},\\
            52/3 &\text{at even widths}.
        \end{cases}                                             \tag{1}
\]
There is a simultaneous bound at every phase for the two inputs
of the [mixed terminal](rank-birth-mixed.md). For \(I=[A,B)\),
\(\bar I=[-B,-A)\) and \(K=B-A\),
\[
      \lambda\big(N(I)+N(\bar I)-2n\big)
          \le 2n(K+2n-1)+12n.                                   \tag{2}
\]
The last \(12n\) can be dropped for \(\lambda=10\). For instance,
in two orientations over \(K=2n\) ticks at even widths the
fraction of marked site-ticks is at most \(3/26+O(1/n)\).

## Accounting for mass at a single step

Let x be a Catalan row with pile sites numbered from zero,
with zero exterior piles. Use 1 for an occupied site and 0
for an empty site in support patterns. Define

* C as the number of adjacent pairs 11,
* J as the number of 10 edges whose left pile is one,
* L as the sum of \(x_i-1\) at centers of triples 111.

The potential
\[
       \Phi(x)=\sum_i\left(2i x_i+
                           \binom{(x_i-1)_+}{2}\right)
\]
satisfies
\[
      0\le \Phi\le n(n-1),\qquad
      3C+J+L=n+\Phi(x)-\Phi(x').                               \tag{3}
\]
For the range, number particles from 0 in left-to-right order.
The first particle at i has index at least i, so the sum of
indices there is at least \(i x_i+\binom{x_i}{2}\).

For the identity let H sum \(x_i-1\) on 10 edges, R count those
edges with \(x_i>1\), and G sum \(x_i-1\) on centers of 011.
The occupied sites with occupied successor contribute \(C+G+L\)
particles. The remaining piles contribute \(H+R+J\).
In the [inverse update](rank-prefix-input.md), the first moment
\(\sum i x_i\) changes by \(H-C\) from the edge transfers.
The binomial part changes by \(G-H+R\). Each center of 011
gains one particle. Each pile of size \(x_i>1\) facing a vacancy
resets to zero or one and sends \(x_i-1\) into the vacancy, a
net loss of \(x_i-2\) in the binomial sum. This proves (3).

## Pairing the two signs

For a birth at t write h for its initial pile, a for the number
of initial occupied ticks without a left neighbor and b for the
number of subsequent collision ticks, ending at the drop
\(e=t+a+b\). At the final b ticks the left neighbor is present
and the pile is a constant X. Its right neighbor is occupied
except at e. Thus those b ticks contribute
\[
              3b+f(b,X),\qquad
              f(b,X)=[X=1]+(b-1)(X-1)
\]
to (3), counting each collision at the right member of its pair.
These contributions are disjoint across episodes. The unused
terms are nonnegative.

Every positive birth with \(d=b-h>0\) has a distinct
[reflected negative episode](rank-birth-positive.md#reflecting-an-episode)
at the same site, interchanging h and b and preserving a.
Since \(b\ge2\), the positive episode alone contributes at
least one extra unit from f. The pair therefore contributes
at least \(3(b+h)+1\ge7+3d\). Summing (3) around the lap gives
the weighted estimate
\[
                        \sum_{d>0}(7+3d)\le np,                 \tag{4}
\]
where each positive birth supplies one summand.

## A transfer between neighboring sites at even widths

The [alternating sectors](support-alphabet.md#two-ticks-at-even-width)
give odd X at every drop. The case \(a=0\) has h and b odd
and \(X=h\). For \(a>0\) both h and b are even. Indeed the
left neighbor is absent on the first occupied tick exactly
when h is even, and its return forces a odd in this case
by [birth timing](rank-birth-positive.md#short-positive-episodes-and-their-neighbors).

A drop from \(X>1\) gives a birth at the next site with
\(h=X-1\) and \(a>0\). Conversely, a birth with \(a>0\)
requires its donor to vanish in that transition, hence to
drop. Site zero always stays occupied and the last pile is
at most one. These transfers therefore pair exactly, even
on a single transition.

Multiply (3) by three. Assign each episode the adjusted cost
\[
     Q=9b+3f(b,X)+\pi(X-1)-[a>0]\pi(h),\qquad
     \pi(0)=0,\quad\pi(2)=13,\quad\pi(4)=\pi(6)=\cdots=-5 .
\]
The added and subtracted terms cancel by the transfers above.
All Q are nonnegative. For \(a=0\) use \(9b\ge9\). For \(a>0\)
use \(b\ge2\) and
\(3f(b,X)+\pi(X-1)\ge3\), checking \(X=1,3,\ge5\).

Each reflected pair with \(b>h\) now costs at least
\(52+9(d-4)_+\).

* For \(a=0,h=1,b=3\) the cost is \(36+3+13=52\).
  For \(a=0,h=1,b\ge5\) it is \(9d+16\).
* For \(a=0,h\ge3\) it is at least \(9(b+h)-10\ge9d+44\).
* For \(a>0\) the two incoming credits sum to at most eight
  because \(b\ge4\). The cost is at least
  \(9(b+h)+6-8\ge9d+34\), with \(d\ge2\).

Thus at even widths
\[
                    \sum_{d>0}(52+9(d-4)_+)\le 3np.           \tag{5}
\]
Together (4) and (5) prove (1).

## Short windows

Write \(P(v)=\sum_{j<i}x_j(v)\). Reflection maps an episode
\([t,e]\) to the inclusive interval
\[
               [P(e)-n-e,\ P(t)-n-t-1].
\]
Consequently every complete episode in I has its partner in
\([-B-n,-A)\), and a complete episode in \(\bar I\) has its
partner in \([A-n,B)\). Count the two enlarged windows as
separate copies even when they overlap. Within each copy the
direct positive episodes and the partner negatives are disjoint
at each site. At most one birth per site in each original
window can have its drop outside that window.

Each enlarged window \([u,v)\) has total cost in (3) equal to
\(n(K+n)+\Phi(x(u))-\Phi(x(v))\le n(K+2n-1)\).
With the even-width adjustment the total is tripled. Incomplete
episodes in that window can then contribute as little as
\(-18\) combined per site. The episode cut on the left can have
an outgoing term of \(-5\) at its drop, and the episode cut on
the right can have \(-13\) at its birth. All other terms of
incomplete episodes are nonnegative. Dividing by three gives
the possible loss of \(6n\) per window in (2).

## Mean information per site

Take a uniform random starting phase on the lap. For any fixed
set of positive values, let \(H_i(K)\) be the binary Shannon
entropy in bits of the length-K membership word of \(B_i\).
Include a blank site zero. Then
\[
      \frac1n\sum_i H_i(K)\le
      \begin{cases}
           0.435 K+O(\log(K+1)) &\text{at any width},\\
           0.248 K+O(\log(K+1)) &\text{at even widths}.
      \end{cases}
\]
Use units of \(s=1\) tick in general or \(s=2\) ticks at even
widths. Reveal the alignment at a cost of at most one bit.
In \(M=\lceil K/s\rceil\) possible slots the minimum separation
of hits is \(g=3\) or \(g=2\) slots respectively. Given m hits
the number of choices is at most
\(\binom{M+g-1-(g-1)m}{m}\) by removing the compulsory gaps.
Revealing m costs at most \(\log_2(M+1)\) bits.

Put \(A=M+g-1\). The logarithm of that binomial is bounded by
\(A f_g(m/A)\), where
\[
       f_g(r)=(1-(g-1)r)\,
                H_2\left(\frac{r}{1-(g-1)r}\right)
\]
and \(H_2\) is binary entropy. This function is concave by the
perspective of entropy and increasing through \(r=1/8\) for
both gaps. By (1) the mean of \(m/A\) over sites and phases
is at most \(s/\lambda\le1/8\). Jensen's inequality gives
the stated bounds from \(f_g(s/\lambda)/s\).
This controls typical information. Rare factors can still
affect the maximum factor ratios needed by the counting algorithm.

Run [rank_birth_density.py](rank_birth_density.py) to verify (3)
on all Catalan rows through width 10 and the episode, credit and
window calculations on packed laps through width 30.
