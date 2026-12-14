# Choosing release cuts independently in each short window

Use the packed inverse lap at width n. On every interval J of
\(3n\) consecutive ticks, count releases across cut j using
\[
  N_j(J)=\#\{t\in J:F_j(t)\ge B\},\qquad
  U_j(J)=\sum_{v=j-3}^j N_v(J).
\]
Here \(P_j\) is the mass before j, \(F_j(t)=P_j(t)-P_j(t+1)\),
and \(B=2\) in general or \(B=3\) at even widths. Extend time
periodically. Only use \(U_j\) for \(4\le j\le n\).

**Theorem.** Suppose for some positive integer \(m=m(n)\) and
each J we can choose cuts of maximum spacing m including the
exteriors, with every interior chosen cut at least four and
\(U_j(J)\le r\). If \(m(1+r)=o(n)\), every interval total
has \(\exp(o(n))\) different cyclic \((2n+1)\)-words uniformly
in its spatial endpoints.

This gives a sufficient bound on [short mass histories](rank-block-anchor.md)
using ordinary windows alone. The grids for a window and its
reflection may be completely disjoint. The
[mixed local test](rank-native-mixed.md) allows a larger product
of spacing and counts when the same cuts can be used. Neither
hypothesis is established on the packed laps. Long factors
still need separate control.

The key is to retain the change in prefix mass in the
[four-site drift estimate](rank-native-discharges.md).
A large release travels to a later cut and can pay for nearly
all of its own size there. On the other hand a long collision
forces collisions on cuts to its right. The lengths of these
runs cancel when we sum over alternating choices of cuts from
the two grids.

## An inequality on three cuts

For an interval \(I=[a,b)\) of ticks use
\[
                    I^*=[1-b-n,1-a).
\]
Write \(C_i\) for the number of maximal runs of \(F_i=-1\)
of length at least B within I, and \(Y_i\) for the **total
length** of these runs. Use \(d=6,c=1\) when \(B=2\) and
\(d=4,c=2\) when \(B=3\). Put
\[
 E_j=\#\{t:t,t+d\in I,\ F_j(t)\ne F_j(t+d)\}.
\]
For \(4\le i<j<l<n\) we claim
\[
 \frac{E_j}{2cd}\ \le\
   Y_l-Y_i + P_l(a)-P_j(a)
   +400(1+l-i)\big(1+U_i(I^*)+U_j(I)+U_l(I^*)\big).          \tag{1}
\]
The three counts on the right can use two different time
intervals. The \(Y\) terms on both sides use ordinary time I.

### Keeping the drift on the central cut

Put \(G_j=\min(F_j,B-1)\) and \(W_j=\sum_I(F_j-G_j)\).
For any interval of ticks, with its own E, we have
\[
           \frac{E_j}{2cd}+\sum_I G_j\le80(1+U_j(I)).       \tag{2}
\]
Indeed on each full d-step block the
[potential inequality](rank-native-discharges.md#extending-the-potential)
says that the indicator of unequal endpoint masses plus c times
the sum of G is at most the potential increase plus A times
the number of large releases on the four cuts. The potential
range is at most 40 and \(A\le57\). Sum on each residue modulo
d, including all full blocks and allowing at most \(2(d-1)\)
leftover ticks at cost at most \(B-1\) per tick for G.
Each flux mismatch requires unequal masses d apart at the
same tick or the next, so the mass mismatch count is at least
\(E_j/2\). Divide the summed bound by cd to obtain (2),
using \(40/c+2(d-1)(B-1)\le50\).

For each long collision run counted at i, remove its ticks
except the last \(j-i\), removing none if shorter. Throughout
the removed part \(F_j=-1\), since a collision continuing for
one more tick forces a collision one cut to the right. At
least \(Y_i-(j-i)C_i\) ticks are removed. Comparisons across
the seams cost at most \(2dC_i\) failures. Apply (2) to the
remaining intervals and add, obtaining
\[
 \frac{E_j}{2cd}+Y_i
 \le P_j(b)-P_j(a)+W_j
       +80(1+C_i+U_j(I))+(j-i+1)C_i.                       \tag{3}
\]
By the [reflected run identity](rank-native-mixed.md#counting-the-short-histories),
\(C_i\le1+N_i(I^*)\).

### Bounding ordinary mass gains on the right

For any union L of s disjoint nonempty subintervals of I,
\[
                 -\sum_L F_l\le Y_l+86s+80U_l(I^*).         \tag{4}
\]
To see this consider one subinterval \([u,v)\). Write
\(z(t)=t+n-P_l(t)\). If \(z(u)=z(v)\), every tick in the
subinterval is a collision. Charge its length to \(Y_l\)
if at least B, or at most \(B-1\) ticks otherwise.

In the other case let x and y count the initial and final
consecutive collisions within the subinterval. By the
[clock identity](rank-block-reflection.md#columns-between-two-clocks)
\[
                 P_l(v)-P_l(u)=x+y+\sum_{[1-z(v),-z(u))}F_l.
\]
Indeed the clock first attains or exceeds \(z(v)\) at
\(v-y\) and first exceeds \(z(u)\) at \(u+x+1\).
Every positive reflected flux in the displayed sum is the
length of an internal collision run. This follows by
differencing the same crossing times on successive columns.
Thus the contribution to \(W_l\) from this sum, together with
x and y, is at most the number of ticks in this subinterval
belonging to the runs in \(Y_l\), plus \(2(B-1)\) for short
end runs. Apply (2) to the reflected sum after subtracting
its W. The reflected intervals are disjoint by monotonicity
of z and lie in \(I^*\). Summing proves (4).

### Following the central releases

Let \(h=l-j\), and put \(S=P_l-P_j\). Among large releases at
j during I follow those of size \(f>h\). Just after such a
transfer the pile at j is f. Stay with the pile if the next
site is occupied, otherwise move one site right with the
transferred mass. A stay cannot decrease the size and a move
loses one unit. Distinct trajectories never merge since a
move must enter an empty site. This includes the arrival of
a new release at j.

Until reaching cut l each trajectory still has positive
mass. Charge \(f-h\) to its positive transfer across l or,
if no such transfer occurs within I, to its remaining pile
in the strip at b. The exit ticks X are distinct and the
remaining piles disjoint. Thus
\[
                   W_j-hN_j(I)\le S(b)+\sum_X F_l .
\]
This also holds for releases of size at most h since those
make a nonpositive contribution on the left. Consequently
\[
 \begin{split}
 P_j(b)-P_j(a)+W_j
   &\le S(a)+hN_j(I)-\sum_{I\setminus X}F_l\\
   &\le S(a)+hN_j(I)+Y_l+86(1+N_j(I))+80U_l(I^*).
 \end{split}
\]
Use (4) for the second line. Substitute in (3) and absorb
constants to obtain (1).

## Interleaving the two grids

Here is a necessary condition at many spatial scales.
Suppose one spatial interval total has at least \(2^{\epsilon n}\)
different cyclic words of length \(2n+1\), for fixed \(\epsilon>0\).
For sufficiently large n there are constants
\(\eta,\delta,\kappa,\gamma>0\) and a positive integer D
depending only on \(\epsilon\), a common band of
\(\lfloor\delta n\rfloor\) consecutive interior cuts at least
four, and at least \(2^{\gamma n}\) disjoint intervals I of
\(2n\) ticks with the following properties.

* For every I and every j in the band, \(E_j\ge\eta n\).
* For **each** \(1\le m\le\kappa n\), every group of Dm
  consecutive cuts in the band contains m consecutive cuts
  on which
  \[
                          U_j(J)\ge\gamma n/m
  \]
  with the **same** J for all m cuts. Take J to be I or
  \(I^*\). The choice may depend on the group, I and m.
  We can take \(\kappa<\delta/(2D)\).

For the first part take all cuts with \(E_j<\eta n\) together
with the two exteriors, omitting interior cuts below four.
Each selected flux word has at most \(1+\eta n\) pieces of
period d by splitting at the later tick of each mismatch.
If the maximum spacing is at most \(2\delta n\), the
[short history count](rank-native-mixed.md#counting-the-short-histories)
with this piece bound gives fewer than \(2^{\epsilon n/2}\)
possibilities for the interval total when \(\eta,\delta\)
are small enough. Thus exponentially many starts have a gap
exceeding \(2\delta n\). There is room for the claimed band
even after excluding indices below four. Fix the band by
pigeonholing, then choose starts greedily so that even the
unions of each I with its \(I^*\) are disjoint across starts.
These steps cost only polynomial factors.

For the second part choose a fixed positive integer q with
\(q\eta/(2cd)>4\) and put \(D=2q+1\). Suppose a group of Dm
cuts violates the claim. Divide it into D consecutive groups
of m. We can choose one cut from each, giving
\[
             i_0<j_1<i_1<\cdots<j_q<i_q
\]
where the i cuts have \(U_i(I^*)<\gamma n/m\) and the j cuts
have \(U_j(I)<\gamma n/m\). Apply (1) on every triple
\((i_{a-1},j_a,i_a)\) and sum. The Y terms telescope to at
most \(2n\). The initial strip masses sum to at most n by
disjointness. Since \(1+i_a-i_{a-1}\le3m\), this gives
\[
              q\eta n/(2cd)
                \le3n+1200q(m+3\gamma n).
\]
Choose \(\kappa\) and \(\gamma\) sufficiently small for a
contradiction, also reducing \(\gamma\) as needed for the
count of starts.

Finally under the hypothesis of the theorem we may use the
same m as the maximum grid spacing, since \(m=o(n)\).
Each block of m consecutive interior cuts contains a selected
cut for its own J, extending I to a \(3n\)-tick interval
when needed. Its count is at most \(r=o(n/m)\), contradicting
the necessary condition. This proves the theorem.

The [tests](test_rank_native_interleave.py) check the endpoint
clipping and reflected run lengths through width 13 and follow
individual releases on sampled packed windows through width 24.

    python3 -m unittest test_rank_native_interleave test_rank_native_mixed test_rank_native_drift
