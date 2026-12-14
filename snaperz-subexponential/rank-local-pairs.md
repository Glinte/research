# Two neighboring collision masks suffice at every width

On the inverse packed lap of width n write
\[
 M_j(t)=[x_{j-1}(t)>0][x_j(t)>0],\qquad 0\le t<p,
\]
using exterior zeros. Take D to be the maximum of one and the
number of distinct length-k factors divided by k over all
**pairs** \((M_j,M_{j+1})\) and all positive k, without wrapping.

**Theorem.** From n alone the existing counter finds the packed
period, midpoint bit and physical pulse count in deterministic
\(\operatorname{poly}(n,D)\) bit work. This includes odd widths.
There is no extra ambiguity parameter or transfer list in the
bound. Proving \(D=\exp(o(n))\) remains open.

The key is to use three readings of the same sequence of runs.
One contains two shared fields. Each other reading contains
one of those fields and enough data to finish the reconstruction
given the other field. Many ways of aligning either reading
force periodicity of the corresponding shared field. If both
alignments vary a lot, the two periods must fit together since
the shared fields are already jointly compressed.

## A lemma on three compressed readings

Consider five words of equal length, written B, K, U, X, Y.
Suppose
\[
              (B,K),\qquad (B,X),\qquad (K,Y)
\]
each have binary concatenation grammars of size at most g,
counting terminal rules. Suppose also, over all occurrences
of any fixed-length interval, that

* the three fields \((B,K,X)\) on that interval allow at most c
  different U words there, and
* the same holds using \((B,K,Y)\).

Then \((B,K,U)\) has factor ratio \(O(cg^4)\), with an absolute
implied constant. No alignment algorithm is required for this
size bound.

### Group the factors

Fix a length m. Ignore \(O(m)\) starts near the ends, so that
the interval \([-2m,3m)\) relative to a factor's start fits.
In each grammar descend to the lowest rule occurrence containing
that interval. Its seam lies strictly inside. Record the rule
and the bin containing the factor start in the rule, using bins
of m positions. There are at most seven relevant bins per rule
by the seam condition. Group the starts by these three records,
giving \(O(g^3)\) groups.

In one group use the left end of each bin as the origin of its
rule word. A member has three offsets \(a,b,d\) in \([0,m)\),
in the order displayed above. Write
\[
                      s=b-a,\qquad t=d-a .
\]
If there are at most \(2g+1\) different s, then choosing a and s
fixes the first two factors and allows at most c outputs. This
costs \(O(cgm)\) factors. The same bound holds with t in place
of s, using the first and third factors.

### Many shifts force compatible periods

Otherwise both sets of shifts have more than \(2g+1\) members.
In the first rule the interval \(I=[-m,3m)\) lies inside every
member's enlarged interval and contains every central factor.
Throughout I the B field agrees with the second rule's B field
shifted by s for every occurring s. Thus every positive difference
of two such shifts is a period of B on I. Indeed at two positions
in I differing by this amount the two readings can use the same
position of the second rule. The same holds for K using t.

Let p and q be the respective least periods of B and K on I.
All shifts have magnitude below m. Taking the smallest positive
spacing in each set shows
\[
                           h=\max(p,q)\le m/g .
\]
All s agree modulo p, and all t agree modulo q. To see the first
claim, a shift difference below \(2m\) gives two equal length-p
factors in I with that spacing. The repeated p-letter block is
primitive by minimality. Its p rotations are different, so the
spacing is a multiple of p. The argument for q is identical.

In the first rule, length-h factors in I determine both starting
residues by the same rotation argument. They therefore number
at least
\[
                     \min(4m-h+1,\operatorname{lcm}(p,q)).
\]
They number at most gh by the grammar seam bound, since this
rule occurs in the first word. But \(gh\le m\). Consequently
\[
          \min\left(\frac p{\gcd(p,q)},\frac q{\gcd(p,q)}\right)
          =\frac{\operatorname{lcm}(p,q)}h\le g .
\]

### Counting phases in the other rule

Suppose first \(q/\gcd(p,q)\le g\). Since s is fixed modulo p,
it takes at most g residues modulo q. Fix b and that residue of s.
The second factor supplies B and X. Also \(a=b-s\) is fixed
modulo q, so the first rule supplies a unique K factor on I.
These choices allow at most c outputs. This costs at most cgm
factors in the group. When \(p/\gcd(p,q)\le g\), instead fix d
and the residue of t modulo p. The third factor supplies K and Y
and the first supplies B by periodicity. Multiplication by the
number of groups proves the lemma.

## Application to collision histories

Fix a site j from 1 to n−2. Number the runs of \(M_j\)
ones in order from zero. On run i write

* \(R_i\) for the length of the preceding gap of \(M_j\) zeros, including any
  trailing zeros in the first gap, and \(b_i\) for the run length,
* \(w_i\) for the \(M_{j+1}\) bits in that gap, \(g_i\) for the
  presence of a one, and \(K_i\) for the string from the first
  through last one, empty if none,
* \(a_i\) for the initial duration of the associated positive
  run of site j before \(M_j\) becomes one,
* \(d_i\) for the number of gap ticks strictly after the last
  \(M_{j-1}\) one in that gap, zero if none,
* \(u_i\) for the positive transfer bit from j to its right at
  the end of the **preceding** \(M_j\) run.

Use cyclic indices in the identities below, writing
\(\bar i=r-1-i\) for r runs. Set
\[
   T_i=\begin{cases}\text{last bit of }w_i&g_i=1,\\
                        [b_i=1]&g_i=0,\end{cases}
   \quad V_i=T_{\bar i}.
\]
In the lemma use these cores as K and take
\[
    B_i=(R_i,b_i),\quad U_i=u_i,
    \qquad X_i=d_i,\quad Y_i=V_i.
\]
All three required grammars have size polynomial in n and D.

1. The pair \((M_j,M_{j+1})\) gives \((R,b,K)\) by
   [splitting the grammar at run boundaries](rank-ambiguity.md#from-the-joint-record-to-the-period).
   Use the [factor bound](local-history.md#4-bounding-the-number-of-phrases)
   to get the initial grammar. Each K is a slice of a gap word,
   so the polynomially many distinct K values have short names
   and polynomial-size grammar expansions.
2. The preceding mask pair \((M_{j-1},M_j)\) supplies
   \((R,b,d)\) by the same construction. Count d at grammar
   joins just like R, retaining the distance after the last
   one on an unfinished gap.
3. Reversal of the run word of \((M_j,M_{j+1})\) supplies
   \((K,V)\) since \(K_i\) is the reversal of \(K_{\bar i}\)
   by [reflection on units](rank-gap-odd.md#an-erased-clock).

Both decoders read backward, starting with the one bit of u
immediately after the interval. Use cyclic indices at the seam.
Thus c equal to two suffices on every interval.

**Using d.** The rules are
\[
  u_i=\begin{cases}
       [b_i>1](1-[d_i=1]) & g_i=0,\\
       |K_i|+2-d_i-u_{i+1} & g_i=1 .
      \end{cases}
\]
Indeed by the [gap decoder](rank-gain.md#which-part-of-the-gap-is-occupied),
\(a_i=1\) exactly when \(d_i=1\), and any positive a equals d.
At site one both a and d vanish. If no gain occurred, the first
formula is the [preceding column rule](rank-local-gains.md#which-transfers-can-the-preceding-column-see).
If a gain occurred then \(a_i>0\), and the time from the first
gain through the first \(M_j\) hit inclusive equals \(a_i+u_i\).
It also equals \(|K_i|+2-T_i\), since there is at most one trailing
zero after gains. The final bit \(T_i\) then equals \(u_{i+1}\).
This gives the second formula.

**Using V.** The rules are
\[
  u_i=\begin{cases}
       V_i-[b_i=1]+u_{i+1} & g_i=0,\\
       V_i & g_i=1 .
      \end{cases}
\]
Use the [transfer difference](rank-gain.md#a-difference-from-two-readings-of-the-same-word)
\(u_{i+1}-u_i=T_i-V_i\). Off gains T is known from b, and
on gains T equals the outgoing transfer bit \(u_{i+1}\).

The lemma and the factor-to-grammar bound give a polynomial-size
grammar of \((R,b,K,u)\). On gains read \(T_i=u_{i+1}\) by
one-letter lookahead. Recover w by appending \(1-T_i\) zeros
to K and padding on the left to R. Off the gains w is all zeros.
Thus the original run names and all final transfer bits are
available jointly. Expand the records back to ticks with each
transfer bit at its run end, rotating to the lap origin.
This direct proof does not require the separate addition or
ambiguity test in the [local gain argument](rank-local-gains.md).

The [transfer decoder](rank-gain.md#resolving-marks-with-transfers-in-the-preceding-column)
now supplies the missing support at every site from two onward.
The head is always positive and site one's support is \(M_1\).
The [separate support and collision criterion](rank-gap-odd.md#when-the-support-word-is-already-available)
gives the claimed cost, including discovery of all predictions.
The proof uses the true histories only to bound their size.

In fact D and the [support ratio](support-mirror.md#counting-from-support-words)
are polynomially bounded in each other and n. The construction
just given yields small grammars for the support words
\((S,U,LS)\). Conversely each such word gives \((LS,SU)\) by a
letter map, and prepending the root creates at most one new
substring per length. Thus a subexponential bound on either
ratio implies the same for the other.

## Checks

The [checker](rank-local-gains.cpp) compares each of the two
backward recurrences against the actual transfer bit at every
record on packed laps through width 45. The numeric score it
prints is for the earlier ambiguity test. The proof here needs
neither its value nor a bound on its growth.

    g++ -std=c++17 -Wall -Wextra -pedantic -O3 rank-local-gains.cpp -o /tmp/pairs
    /tmp/pairs --all $(seq 2 45)

## Measuring the remaining parameter

The [substring counter](local_history_measure.cpp) measures D on
the entire inverse lap, including the initial root. It also reports
E, the analogous maximum for a single edge. Each line for site j
uses the pair centered there for D and just its left edge for E.
The [tests](test_local_history_measure.py) compare both with literal
substring sets on reversed forward laps.

    g++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/local-history
    /tmp/local-history --collisions 69

The table gives the maximizing zero-based site and the exact
numerator and denominator of each ratio.

| Width | Period | D for two edges | E for one edge |
|---:|---:|---:|---:|
| 21 | 1874 | 10 · 338/14 | 10 · 361/18 |
| 29 | 11279 | 22 · 2170/14 | 22 · 2703/22 |
| 31 | 115318 | 23 · 29738/22 | 23 · 29602/27 |
| 36 | 37586 | 24 · 3483/21 | 25 · 3857/28 |
| 37 | 386156 | 24 · 153187/26 | 24 · 147144/32 |
| 39 | 705972 | 24 · 326058/27 | 24 · 327114/34 |
| 42 | 185444 | 26 · 70838/30 | 26 · 68414/36 |
| 43 | 2232314 | 24 · 1158393/31 | 25 · 1142029/38 |
| 45 | 729889 | 24 · 366409/28 | 24 · 346844/33 |
| 50 | 439822 | 28 · 136943/33 | 27 · 136951/41 |
| 69 | 1125011 | 28 · 269749/34 | 27 · 263492/41 |

For instance at width 69, site 28 has 1,124,978 possible starts
for a 34-tick window but only 269,749 different windows. Even
the worst ratio over all sites and lengths is below 7934.
Width 43 already exceeds 37,000. These finite values do not
give a growth law. Projection gives \(E\le D\). The theorem
needs the joint pair bound, and the measurements do not show
that a bound on E would suffice.
