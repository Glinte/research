# Repeated prefixes at a kernel cut

The [prefix duration bound](rank-prefix-duration.md) counts how
often a closing prefix recurs inside one enclosing gap. At the
most frequent long close in several of its examples, cut 16,
all the closing prefixes agree. Their multiplicity inside a
gap at m can be bounded using only a return permutation on
\(m-16\) particles, with no dependence on the original width n.
The relevant statistic is the **number of returns strictly below
a cycle maximum**. In particular the bound still applies to
cycles that never occupy the terminal site.

The argument works at \(c=2,4,8,16\), the [unimodal
kernels](unimodal-return-kernels.md) having positive free time.
Write \(d=2c-1\) locally, and take \(q=1,5,15,435\) respectively.
For \(m>c\) put \(w=m-c\). Use ordinary time.

## Which cycles to use

Let \(Q_j=A_c^j 1^c\). On Catalan suffixes v of width w use
\[
        T(v)=A^q E P^d v,\qquad \ell(v)=d+q+v_0 ,
\]
where \(P\) sweeps only the tail, \(J(u)=A(u+e_0)\), and
\(E(a,z)=J^a(0,z)\). This is conjugate by \(P^d\) to the
[kernel return](unimodal-return-kernels.md#3-a-canonical-first-return-with-the-full-endpoint-and-clock)
\(F=P^d A^q E\). Starting at \(Q_q\Vert v\), take the next
\(\ell(v)\) outputs, including the first and last. The first
is a close at c and the last is \(Q_q\Vert T(v)\). Denote
the position of particle m on the first output by \(f(v)\),
and its maximum on these outputs by \(h(v)\).

Indeed the first c sweeps pull the leading pile \(a=v_0\)
all the way to site zero. The following \(c-1\) sweeps fill
the initial pipeline. The tail z evolves independently on
these d sweeps starting at site \(c+1\). The next a sweeps
perform the injections on \((0,A^d z)\) starting at site c.
They give \(1^c\Vert E P^d v\), followed by q independent
ordinary sweeps of the prefix and suffix. This is the
[all-suffix identity](unimodal-return-kernels.md#2-the-all-suffix-collapse-identity)
started just before the pull. It also computes f and h using
only width at most w. With empty tail mass, f is \(c-1\)
and the first d outputs never exceed this height. Otherwise
their heights are \(c+1\) plus the successive heights of z.
During injections and the last q sweeps add c to the suffix
height.

The first c pulls keep particles c and \(c+1\) tied to the
same descending pile. During the pipeline fill and injections
the occupied initial segment through particle \(c+1\) has no
holes. Exactly the final q outputs have a free cut c, since
\(Q_1,\ldots,Q_q\) all have empty terminal. Thus each step of T
gives precisely one close. Its first \(c+1\) positions are
independent of v by the pull at site \(c-1\).

## A bound independent of the enclosing width

For each T-cycle set \(H=\max h(v)\) on that cycle. In the
expanded physical cycle count marked closes at c on each
maximal interval with particle m **strictly below H**. Write
\(B_c(w)\) for the largest count, over all T-cycles.
This only uses the two fields f and h. Traverse the cyclic
list twice, incrementing the current run at \(f(v)<H\)
and taking its maximum, then clearing it whenever \(h(v)=H\).
In particular a peak on the closing tick itself costs no
increment.

**Claim.** In the packed lap at any \(n>m\), every single gap
at m contains at most \(B_c(w)\) closes at c. At \(n=m\)
the number in the full lap is exactly the length of the
T-cycle of \(R_w\). Either count contributes to the duration
bound only when \(k_m\le q\).

The packed orbit lies in the kernel return family because its
root is the section state with reduced input \(R_{n-c}\).
The conjugacy fixes the reduced root, proving the full-lap
case. For a gap at m containing a close, look one tick before
its first such close. Truncate the full pre-close row to m
particles and pad to width m. The first c cells are \(Q_q\),
and the remaining w particles give a Catalan input v, by the
usual position bounds on ranks \(c+1,\ldots,m\).

The truncated m-particle row evolves autonomously from this
input, through the gap and **including** the closing output
at m. On a free output the last particle cannot be blocked,
since a blocked move would give contact. On the final step
it advances from two below the stationary right position b to
\(b-1\), again unblocked. Hence the autonomous cycle of the
truncation reaches \(b-1\), so its peak H is at least that
high. During the gap particle m is at most \(b-2\). All the
counted closes thus lie in one strict excursion below H in
this T-cycle. The argument does not assume the gap is aligned
with a complete return step.

**Sharpness on the entire section.** Take any such excursion
containing a marked close. At the peak immediately preceding
it, append one particle at \(H+1\). This is a valid Catalan
row of width \(m+1\) since \(H\le m-1\). The appended particle
stays fixed throughout the excursion, with the original first m
particles evolving unchanged. The two boundary peaks give
contacts at m, so the excursion is exactly one gap. Immediately
before the first marked close its prefix is \(Q_q\), and the
appended particle lies beyond these sites since \(H\ge c\).
The enlarged cycle therefore also lies on the kernel section,
and each marked close still follows q free ticks. This realizes
the bound on some section cycle. It need not be the packed one.

## Computation

The [census](rank_prefix_kernel.py) tabulates each ordinary
width-w cycle and uses sliding maxima for its q-step powers.
It then visits each reduced state once in the T-cycle traversal.
The cost remains exponential in w. The table gives bounds
for c equal to 16. The last column is the exact full-lap
multiplicity when \(m=n\).

| w | m | Bound for \(n>m\) | Full lap |
|---:|---:|---:|---:|
| 1 | 17 | 1 | 1 |
| 2 | 18 | 1 | 1 |
| 3 | 19 | 1 | 2 |
| 4 | 20 | 1 | 1 |
| 5 | 21 | 3 | 4 |
| 6 | 22 | 4 | 2 |
| 7 | 23 | 12 | 4 |
| 8 | 24 | 17 | 2 |
| 9 | 25 | 26 | 8 |
| 10 | 26 | 41 | 10 |
| 11 | 27 | 61 | 12 |
| 12 | 28 | 78 | 16 |

The [tests](rank_prefix_kernel_tests.py) replay every bridge
through suffix width five for all four kernels. They verify
sharpness by scanning every section cycle with one more particle,
and compare against packed gaps through suffix width six.

    python3 rank_prefix_kernel.py 12
    python3 -m unittest rank_prefix_kernel_tests

The calculation gives no subexponential estimate for these
cycle maxima or the other cuts. It isolates the hidden state
at a kernel cut in a single permutation, even when the ordinary
suffix periods change from one close to the next.
