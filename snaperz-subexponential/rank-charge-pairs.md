# A typical pair of signed charges suffices at all lengths

On the inverse packed lap write \(u_i(t)=b-h\) if site i receives
a positive birth pile h on transition t and the resulting run
takes b collisions from the left. Otherwise write zero. Choose
two distinct receiving sites i and j uniformly **in order**.
Read just the integer word
\[
                        V_{ij}=u_i+2u_j.
\]
Let g be the maximum number of distinct nonwrapping k-factors
divided by k over positive k, with minimum one.

**Theorem.** A sufficient condition for deterministic
subexponential counting from n alone, at every width, is
\[
                       \mathbb E[\log_2 g(V_{ij})]=o(n).
                                                               \tag{1}
\]
Equivalently, for every fixed \(\eta>0\), only \(o(n^2)\)
ordered pairs have score at least \(2^{\eta n}\), since
all scores are at most the period \(p<4^n\). This allows
*every nearby pair* to be exceptional up to any distance
\(o(n)\). One can also use the joint word \((u_i,u_j)\)
throughout since V is its projection. The growth condition
on the actual packed laps is open.

In fact only a bounded number of gaps need testing. For
\(16\le m\le n/10\), count ordered pairs with
\[
       \min_{1\le a\le4}\big||i-j|-am\big|\le7,
                 \qquad g(V_{ij})>Q .
\]
If their number is **less than \(m/384\)** and \(Q\ge1\),
then every individual pile score is at most
\[
          (n+1)^{14}\binom{n+6m+8}{6m+8}\operatorname{poly}(Q).
                                                               \tag{2}
\]
Thus one choice \(m=o(n),\ \log Q=o(n)\) suffices.

The [seven-cut theorem](rank-clock-charges.md) and
[strip replay](rank-charge-bands.md#a-strip-costs-eight-charge-words)
need as many as eight simultaneous charges surrounding a site.
The issue is that some of those charges are consecutive. We use
two alternative lists of eight, keeping only scores between the
lists. Scores *inside* either list may be large.

## Two alternative lists

Here is the word argument, independent of the dynamics.
Use cyclic factors and cyclic scores E, with \(g\le E\le g+1\)
on one lap. Take periodic readings
\[
         A_1,\ldots,A_b,\qquad B_1,\ldots,B_c,\qquad Y
\]
on the same ticks with a common period, with b and c positive
constants. Assume for every k that a fixed k-factor of the A
tuple allows at most C different k-factors of Y at its starts.
Require the same of the B tuple. Put
\[
              F=\max_{i,j} E(A_i,B_j).
\]
Then
\[
                      E(Y)\le C\operatorname{poly}_{b,c}(F).
                                                               \tag{3}
\]
We adapt the [overlap argument](rank-local-pairs.md#many-shifts-force-compatible-periods)
by choosing the reading of largest local period. A direct
cover of cyclic factors avoids grammar costs.

### A small cover of pair factors

Fix k. In each pair word make a graph on its factors on
\([-5k,7k)\) relative to a start. Join factors at consecutive
starts, ignoring direction. It is connected and has at most
\(12kF\) vertices. A maximal set of vertices at pairwise
distance greater than \(2k\) has at most \(12F\) members.
Indeed their balls of radius k are disjoint, and each has
at least k vertices unless the whole graph is smaller.

Every factor has distance at most \(2k\) to a chosen one.
Following that path in the overlaps embeds its central
\([-3k,5k)\) in the chosen word with some shift of absolute
value at most \(2k\). Each step adds \(1\) or \(-1\)
to the shift and no required position leaves the available
interval.

Regard the A and B readings as vertices of a complete
bipartite graph, each pair as an edge e. Group the starts
by their chosen words on every edge and by the bins of their
shifts in intervals of k consecutive integers. There are at
most \((60F)^{bc}\) groups. Within a group take the bin's
left end as the new origin of each chosen word. Each start
has offsets \(o_e\in[0,k)\) so that reading at \(o_e+t\)
gives the actual pair at relative tick t for
\(-3k\le t<5k\).

### The largest local period

For each vertex v choose a reference edge \(f(v)\) incident
to it. Take the v field of that reference word on
\(I=[-k,3k)\), and let \(p_v\) be its least period.
For any incident e the shifts
\[
                         s_e=o_e-o_{f(v)}
\]
align this entire field with the v field on e. Every positive
difference of two occurring shifts is therefore a period on I.
Indeed two positions in I at that distance can be read from
the same position of the e word. If \(p_v\le k\), all these
shifts agree modulo \(p_v\). Each difference is below \(2k\),
so there are identical length-\(p_v\) factors in I at that
spacing. The periodic block is primitive by minimality and its
different rotations are distinct.

Choose v maximizing \(p_v\). Fix \(o_{f(v)}\) in k ways.
If \(p_v>k/F\), there are at most \(2F+1\) possible shifts
on each incident edge, by their spacing. Thus we can specify
all opposite readings for k ticks in polynomially many ways.

Otherwise all \(p_w\le p_v\le k/F\). For any opposite vertex
w, the edge \(vw\) aligns with both references. The shift
congruences fix \(o_{f(w)}\) modulo \(\gcd(p_v,p_w)\).
On the actual interval \([-k,2k)\) both reference fields
apply with their respective offsets. A factor of length
\(p_v\) there determines its starting residues in both
periods by the rotation argument. Therefore
\[
       \min(3k-p_v+1,\operatorname{lcm}(p_v,p_w))
                         \le Fp_v\le k.
\]
It follows that \(p_w/\gcd(p_v,p_w)\le F\), giving at most F
possible residues of \(o_{f(w)}\) modulo \(p_w\). These suffice
for its k-factor. Again we have specified the entire opposite
list in polynomially many ways. The ambiguity C for that list,
the k choices of reference offset and the group count prove
(3).

## Three sites from separate scalar scores

For any three different sites suppose all six oriented V words
have cyclic score at most H. The joint charge word on these
sites has score \(\operatorname{poly}(H)\).

To see this, compare two starts agreeing on the charge triple
through d letters and then differing. Two coordinates have
both their oriented V letters different at d. Indeed take
one changed and one unchanged coordinate if possible. If all
three change, two change in the same direction. Those two V
histories determine both charges since the coefficient matrix
has determinant \(-3\). Take a changed coordinate of the two.
At least one of its two oriented words with the remaining
coordinate changes as well, and that word determines the last
charge given the chosen one.

Each child of a branching d-factor of the triple has such a
comparison with a sibling. For each of the three chosen scalar
words its d-prefix therefore admits two next letters.
By the [branch bound](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length)
there are at most \(36H^2\) possible \((d+1)\)-factors of
this kind per word. The three factors recover the child.
There are constantly many choices of words, so the increase
in the triple's factor count at each depth is \(O(H^6)\).
Summing proves the claim.

## Choosing the lists

Fix a target site h. Use three candidate lists indexed by
\(a=0,1,2\), with one common shift \(0\le x<m\). Their
strip boundaries are
\[
\begin{aligned}
 l_a&=\begin{cases}
 h-(a+1)m+x & h\ge3m+7,\\
 0 & \text{otherwise},
 \end{cases}\\
 r_a&=\begin{cases}
 h+1+am+x & h+3m<n,\\
 n & \text{otherwise}.
 \end{cases}
\end{aligned}
\]
Each strip contains h and has width at most \(6m+7\).
Take the seven charge readings ending at \(l_a\) when
\(l_a>0\), and the one at \(r_a\) when \(r_a<n\).
At least one side is used since \(n\ge10m\).

For sites on different lists their gap is within seven of
one of \(m,2m,3m,4m\). On the same side of h the shift
cancels leaving a multiple of m with error at most six.
From a left reading of list a to a right one of list b the
gap is \((a+b+1)m+1+j\) with \(0\le j\le6\).
For any fixed two distinct lists in order and any fixed
positions in them, each exceptional ordered pair forbids at
most one x. There are at most \(6\cdot8^2=384\) position
choices, so some x has no exceptional pair across lists.

Take the first two lists as A and B. For each cross pair add
any site in the third list. All six oriented scores on that
triple are at most Q before wrapping. Hence every cross pair
has cyclic joint score \(\operatorname{poly}(Q)\).
Either list determines the target pile history with ambiguity
at most
\[
               C=(n+1)^{14}\binom{n+6m+8}{6m+8}
\]
by [the eight-charge reconstruction](rank-charge-bands.md#a-strip-costs-eight-charge-words),
supplying just the initial data. This works at cyclic starts
and for every length. Apply (3) to prove (2).

Finally assume (1). For any small fixed \(\delta>0\) with
\(2\delta<1/10\), try all integers \(\delta n\le m<2\delta n\)
with \(Q=2^{\eta n}\). Each of the \(o(n^2)\) exceptional
pairs is counted at only constantly many m, so some m has
\(o(n)\) exceptions. By (2) the upper limit of the largest
pile log-score divided by n is
\(O(\delta\log(2/\delta)+\eta)\). Let both constants tend
to zero. The [site counter](local-history.md) now gives the
packed period, midpoint indicator and pulse count in
subexponential bit work. The exceptional pairs, gaps and
charge histories need never be supplied to it.

The [finite checks](test_rank_charge_pairs.py) build the
overlap cover on actual and synthetic words, test the scalar
comparisons on every difference triple in \([-4,4]^3\),
and verify the spatial lists at all shifts and target sites
for three widths.

    python3 -m pytest -q test_rank_charge_pairs.py
