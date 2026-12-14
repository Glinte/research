# Sparse differences encode all larger radii

Use the packed notation of [collision diagonals](rank-mask-diagonals.md).
There is a single integer vector stream for each threshold B that
supplies the unknown part of the transfer at **every** cut for
**all** radii \(b\ge B\). Its unconditional mean absolute weight per
site and tick is at most \(2/(3(2B+1))\). The coordinates here use
ordinary time, without deleting any ticks.

## Sparsity on a whole lap and on windows

On each descending diagonal s put
\[
 a_i(s)=(\gamma_i(s-i)-1)_+,\qquad
 V_{i,b}(s)=\min_{|j|\le b}a_{i+j}(s),\qquad
 J_b(s)=(V_{i,b}(s)-V_{i-1,b}(s))_{i=1}^n .
\]
Extend a and V by zeros outside the internal edges. Prefix sums
recover V. Moreover \(V_{i,b}\) is the minimum of \(V_{k,B}\)
over \(|k-i|\le b-B\), by taking the union of the smaller intervals.

For every diagonal separately,
\[
 \sup_{b\ge B}\|J_b(s)\|_1=\|J_B(s)\|_1
 \le \frac{2}{2B+1}\sum_i a_i(s).
\]
Indeed total variation sums the numbers of threshold crossings at
all positive integer heights. Each maximal interval of length L above
or at a given height in a contributes two crossings after trimming
b sites from either end if \(L\ge 2b+1\), and none otherwise.
The surviving intervals use at least \(2B+1\) units each in the
height decomposition of the right side.

Summing over a period gives at most \(2nP/(3(2B+1))\) by the
[potential identity](rank-birth-density.md#accounting-for-mass-at-a-single-step),
since the sum of all run lengths counts collisions. On any T consecutive
diagonals the bound is \(D=2(n-1)(T+n)/(2B+1)\). At each edge the
counted runs are disjoint and can start at most n ticks before the
window since each hit raises the prefix mass by one. Thus all arrays
of V for radii at least B in a T-window together have at most
\(\binom{2nT+\lfloor D\rfloor}{\lfloor D\rfloor}\) possibilities,
recording positive and negative parts of the differences. For
\(T\ge n\) this costs \(O(nT\log(2+B)/(1+B))\) bits.

### A one-sided bound on every diagonal

Every entry of \(J_b\) is at least \(-1\). If a run length
\(\gamma_i(s-i)\) is at least two, the matching transfer leaves
that many particles in the receiving pile. Stays cannot decrease
its size, so the next transfer on the path is positive and sends
at least \(\gamma_i(s-i)-1\). It lies on the same diagonal by
[the path identity](rank-mask-diagonals.md#the-path-in-the-other-time-direction).
A final site cannot receive two particles by the suffix bound.
Thus moving right by one reduces the run length by at most one,
also for lengths zero and one. Taking the positive excess over
one, then the sliding minimum, preserves this inequality.

Consequently even a one-tick vector has weight at most
\(2\max(0,n-2b-1)\), since negative entries can occur only
immediately after the \(n-2b-1\) possible internal centers and
the sum is zero. At even widths the whole vector vanishes on even
diagonals. Indeed a positive matching transfer at inverse time t
from site \(i-1\) requires \(i-1+t\) even by the
[alternating sectors](support-alphabet.md#two-ticks-at-even-width).
The prefix mass \(P_i(t)\) is then even, consisting of complete
pairs and possibly an even head. Hence
\(s=i-t-n+P_i(t)\) is odd, with parity preserved modulo the lap.

## Reading the stream once in ordinary time

Set \(Z_B(t)=J_B(-t)\). For the cut parameters of
[the quantitative comparison](rank-mask-diagonals.md#a-quantitative-comparison-at-a-chosen-cut),
with \(b\ge B\), one has
\[
 E(M_i,N_i)\le \operatorname{poly}(n)\,2^{O(b+1)}
                    C G^3 E(M_i,Z_B).                          \tag{1}
\]
Here \(N_i(t)=M_i(-t)\). The same stream works independently of
the chosen left boundary l.

Use the offset argument there, with the same patterns and margins.
Fix just the **ordinary** nearby masks and terminal support bits,
and at replay start the strip row and prefix mass before l. This
costs \(2^{O(b+1)}G(n+1)C\) classes. Also fix the ordinary
\(Z_B\) pattern on \([-m,m)\) about u. This costs \(O(E(M_i,Z_B))\)
by the same shift argument with the central ordinary m-word of least
period greater than \(m/8\). The alphabet size of the extra stream
does not enter that argument.

Induct in actual inverse time t on the replay interval
\([-3m/4,3m/4)\) about u. If \(M_l=1\) the current is \(-1\).
Otherwise, given the common \(P_l(t)\), read the vector at
\[
                           t+n-P_l(t)-l .
\]
The displacement is at most n. Prefix summation and the spatial
minimum give
\[
 V_{l,b}(-t-n+P_l(t)+l)=(H_{l,b}(-q)-1)_+
\]
by (5) there, where \(t=t_q\) in each sample separately.
The indicator of a positive minimum is determined by the common
supports, since it is exactly survival of the central transfer
through b positive transfers on each side. So (6) there gives
equal currents and \(P_l(t+1)=P_l(t)-F_l(t)\) continues the induction.

Thus each class has just one offset by the ordinary strip replay
and reflected rank identity in that comparison. The offset estimate
costs at most a further polynomial times \(G^2\), proving (1).

In particular, assume the ordinary pair hypothesis (2) there.
If the adjacent score reaches \(2^{\epsilon n}\) along a subsequence,
then on that subsequence there is a constant \(c>0\) such that for
every fixed B at least cn edges i satisfy
\[
                            E(M_i,Z_B)\ge 2^{cn}
\]
for large n. Indeed the [interval argument](rank-mask-diagonals.md#from-one-cut-to-an-interval)
gives at least \(\rho n\) edges with reflection score at least
\(2^{\rho n}\). Discard those with \(i\le\rho n/2\) and the
\(o(n)\) edges lacking uniformly subexponential ordinary scores
outside \(o(n)\) partners. For each remaining i choose l and r
as there with \(b=B\), so that \(\log_2 C\le\rho n/4\)
and \(G=2^{o(n)}\). Now apply (1).

The window count alone still has a factor n in its exponent per
tick. Controlling the all-length joint scores remains open.

The [tests](test_rank_mask_survival.py) check monotonicity,
the lap bound, recovery at successive radii and shifted readings
against direct pile paths through width 16.
