# The rank interval of a passage of atoms

The [physical barrier rule](terminal-barrier.md) at both ends has
an exact description in terms of **first contacts of ranks**.
It handles an activated region with surplus mass. Every fully
shortened start is covered by a finite contact deadline, and the
[aligned counter](terminal-aligned.md) gives a comparison with
the [rank merge bound](rank-merge.md).

[Code](terminal_rank_transfer.py) · [Tests](test_terminal_rank_transfer.py)

## The interval

Take a nonempty passage from mark v to u lasting T ticks.
Clip off the lower singleton of v when present. Write w for
the remaining width and y for this clipped row after **one**
ordinary sweep A. Put

\[
                s=|z(v)|+1,\qquad d=T+f(u)-1 .
\]

Site and particle numbers start at one. Let \(c_i\) be the
first time, starting at y at time zero, when particles i and
\(i+1\) differ in position by at most one under ordinary sweeps.
Allow infinity. Set

\[
\begin{aligned}
  a &= \max(\{0\}\cup\{i<s:c_i>d-i\}),\\
  b &= \min(\{w\}\cup\{i\ge s:c_i\ge T\}).
\end{aligned}                                                    \tag{1}
\]

**The removed masses are a on the left and \(w-b\) on the right.**
The shifted clipped row of the shortened start consists precisely
of particles \(a+1,\ldots,b\) of y, translated by \(-a\).
In particular this interval includes the first particle of the
central pile, at rank s.

### Proof

Across an initial gap at least two, let j be the empty site
immediately before the right particle. Its first activation
time is exactly the first contact time. Until then the right
particle stays fixed and the left one must reach j. On that
tick the right particle can also move left onto j. Every empty
site of this gap has been visited by then, by unit particle
speed. The same proof works in inverse time, where the right
particle still stays fixed on a first contact after time zero.
An initially empty site's first positive time in either direction
depends only on the prefix through that site. In a forward sweep
its outgoing gate preserves positivity and is idle at zero.
In an inverse sweep it is idle on a zero input.

The initial left word z is balanced. Its outgoing gate is idle
on the first sweep by turn validity, so y has a balanced prefix
of length \(s-1\) and a positive site s. All right positions up
to the final occupied site of y are available for the test below.
Clipping the lower singleton cannot affect the first hits being
tested. For the left, all positions in z agree with its isolated
first hits.

Suppose \(i<s\) fails the rank deadline in (1), with i the
largest such index. The deadline \(d-i\) is nonnegative by
the [left budget](terminal-passage.md#the-prefix). There is
an initial free gap, with the site j above satisfying \(j\le i\)
by the Catalan inequalities. This site stays empty through
\(d-i\). Every site from \(j+1\) through \(s-1\) activates in
that time, since each initial hole lies in a later gap up to
cut \(s-1\). This part runs with a closed left edge. Hence its
mass \(s-1-i\) is at least its length \(s-1-j\). A first
prefix deficit would be a permanently empty cell after a
balanced word. This proves \(j=i\), so this is a physical
left miss. Conversely, if a left site k is missed through
\(d-k\), the gap containing k ends just before a particle
at some \(j+1\) with \(i\ge j\ge k\). Contact at that gap
by \(d-i\) would have visited k. Thus (1) gives exactly the
last physical miss.

For the right, a site after s silent on the T outputs has the
same mass to its right on input and first output, since its
outgoing gate is idle. Such a site with positive mass beyond
it is in a gap of y. Every gap failing the right test has
its site j silent throughout. Every eligible silent site
belongs to such a gap. The mass after it is \(w-i\), so the
earliest failing cut maximizes the removal. The argument
includes the case of empty code, when the final two sites
of y are both singletons. On the first output the retained positions are
unchanged except for translating past the removed prefix,
which proves the stated interval formula.

## Comparing the two sparsity tests

Use \(J_{\rm rank}\) for the total distinct normalized first-cover
endpoints in [rank merge](rank-merge.md). Use \(J_{\rm bar}\)
for \(J(1,H,n)\) in the [aligned theorem](terminal-aligned.md).
Then

\[
            J_{\rm rank}\le
            \operatorname{poly}(n)(1+H)(1+J_{\rm bar}).           \tag{2}
\]

In fact every **complete** passage used by the aligned counter
can also retain a description by time concatenations, free
rank splits and restrictions in time and rank. Each explicit
tick and each concatenation adds at most one row to a sufficient
set in the [merge converse](rank-merge.md#what-would-suffice-to-prove-sparsity).
That argument works unchanged when restricting to a contiguous
range of ranks. A contact query there is the same query inside
the old row, and a factor of a factor is a factor.

To see this description, at a left lift the final site of the
inserted prefix is empty on every output. Thus the gap to the
next particle is free throughout. A right lift also has such a
site, with further free cuts at the separators of the inserted
forest. Any lower singleton in this case stays separate behind
the outer zero. Shortening projects to the retained particles,
adding back the isolated lower singleton if necessary. A
constant singleton trajectory needs only \(O(n)\) time joins
by doubling. Ordinary probes can restrict away their overrun.
Every probe needed in a successful complete lift supplies its
full trajectory up to the common end. Early stopped certificates
are used only to answer other stops or reject trials. They
never substitute for a needed complete trajectory. This gives
polynomially many description nodes per operation in (1) of
the aligned theorem. The bound by a sufficient set proves (2).

There is a related direct comparison with the
[disjoint-start statistic](rank-cover.md) \(M_1\). Partition
the first lap into maximal aligned dyadic intervals, and each
such interval recursively in halves. At each interval split
the ranks at all cuts free on **every output**. For fixed
span and range there are at most \(1+M_1\) different normalized
starts of resulting components. The singletons account for
the extra one. Each component evolves independently. Its
description is therefore determined by this start and span.
Combine the two time halves, each itself a free rank split
into smaller-time components. With \(O(n)\) span sizes this
proves \(J_{\rm rank}\le\operatorname{poly}(n)(1+M_1)\) by
the same converse.

## Counting activated neighborhoods at arbitrary excess

Number positions from zero here. For a Catalan input of width n
let m be its last occupied position and \(\delta=n-1-m\). Let
\(A_h(t,z)\) be the [finite cover series](mass-kernel-launch.md#a-polynomial-reciprocal-at-every-horizon)
counting rows where every gap makes contact by time h, with
weight \(t^n z^\delta\) and time zero included. For a fully
shortened passage, (1) puts the shifted input in this family
at horizon \(T+f(u)-1\), even if its occupied prefix has more
particles than sites. The shifted input and lower bit recover
the initial mark by one inverse sweep and mark recognition.

There is a positive polynomial matrix \(N_h(z)\), indexed from
zero through h, with

\[
   [t^n]A_h(t,z)=(N_h(z)^{n-1+h})_{h,0},\qquad
   \frac{t}{A_h(t,z)}=\det(I-tN_h(z)).                         \tag{3}
\]

Write \(U_h(t,z)\) for all finite nonnegative words fully
activated under closed inverse sweeps at times zero through h,
weighted by t per particle and z per unit of mass above site
count. Include the empty word. Then

\[
                U_h(t,z)=(1-tz)\,A_h(t,z)/t.                   \tag{4}
\]

Thus (3) also gives the count at each prescribed excess.

### Proof

All contacts by h are equivalent to activation of the first m
sites by h, by the gap argument above. Use the actual initial
piles there, with the remaining positive pile at m discarded.
Their first hits have no dependence on that pile, in either
direction of time. Conversely every such activated prefix and
positive final pile specify one Catalan row after padding with
zeros. Every prefix mass inequality holds by the first-deficit
argument. At each mass and width, the numbers of fully covered
prefixes in the two directions agree by the bijection of
sweeping h times on the prefix. This proves (4), with factor
\(t/(1-tz)\) for the discarded pile. It also lets us prove
(3) with **inverse** first contact times.

Let g be the list of gaps. Its length is \(n-1\), its sum is m,
and \(\delta=|g|-\sum g\). Write \(c_0,\ldots,c_{n-2}\)
for the inverse first contact times on this list, indexed
from zero. Split after every strict right-to-left record of
\(c_i-i\), as in the [site transfer](terminal-opposite.md#physical-blocks).
The times of every piece are unchanged by isolation.

Indeed when splitting after gap i, the left sublist retains
its contact times by the first-hit argument. The head of the
right part stays fixed through \(c_i\). A change at that head
on the next tick can affect the jth gap to its right no
earlier than \(c_i+j\). The [inverse rank gates](facilitated-sweep.md#particle-gates-and-reordering)
run from the right, so a disturbance travels to the right by
at most one particle per tick. The strict record gives each
such gap an earlier contact. Every resulting sublist is itself
Catalan in gap coordinates. Otherwise its first violated
prefix bound would give a permanent unoccupied site before
its last particle. Conversely this propagation argument
permits concatenating any such sublists under the allowance
rule below.

More precisely, define a jump from v to \(v+r\) for each valid
gap list g of length \(r+1\) whose local times satisfy

\[
           c_i\le v+i\quad(0\le i\le r),\qquad c_r=v+r.
\]

Give it weight \(z^{r+1-\sum g}\). These are the weakly upper
triangular entries of \(N_h(z)\), allowing only states at most h.
Add a single unit edge from v to \(v-1\) when v is positive.
For example

    N_4(1) = [ 2 1 1 2 4 ]
             [ 1 0 0 1 1 ]
             [ 0 1 0 0 0 ]
             [ 0 0 1 0 0 ]
             [ 0 0 0 1 0 ]

The source of the next jump can be any value at most the
current destination. This makes the ends exactly the strict
records, and all contact times are preserved. From h descend to
the first source and take the jump for each piece in turn, using
unit descents as needed and ending at zero. This uses exactly
\(n-1+h\) steps. Concatenating the labels inverts the path,
proving the first identity in (3). The unit subdiagonal gives
the second by the lower-left cofactor of \(I-tN_h\).

At z zero the matrix is exactly the
[balanced transfer](terminal-opposite.md#one-matrix-for-rows-and-rings).
Indeed its leading determinants are the same by (4). For an
upper Hessenberg matrix with unit subdiagonal these determine
each new column. Writing \(D_j\) for the determinant through
index j and \(D_{-1}=1\), expansion gives

\[
 D_j=D_{j-1}-\sum_{i=0}^j N_{ij}\,t^{j-i+1}D_{i-1}.
\]

The factors multiplying the new entries have distinct lowest
degrees. To compute the whole polynomial matrix one may
enumerate through width \(h+2\), once per gap list.

## Quantitative growth for variable horizons

Fix \(0\le z\le1\). Write \(a_{k,h}=[t^{k+1}]A_h(t,z)\),
\(\rho_h=\rho(N_h(z))\) and \(\gamma=\sup_h\rho_h\).
At z zero, \(\gamma\) is the
[terminal atom growth rate](terminal-atom-growth.md) \(\beta\).
At z one it covers arbitrary excess. There are absolute positive
constants c and C such that

\[
        \rho_h \ \le\ 4\exp\!\left(
       -\frac{c}{\sqrt{h+1}}\exp(-C\sqrt{\log(h+2)})\right).
                                                               \tag{5}
\]

At [critical weight two](terminal-critical-tail.md) an analogous
gap has exponent \(2/3\), with a corresponding exponential moment
for the finite stopping law. At weights zero through one the
loss from four at a fixed horizon is at least
\(h^{-1/2-o(1)}\). The limit could still be four. For every
\(0<\theta<1\) one has the interpolation bound

\[
        a_{k,h}\le
        4^k(\rho_h/4)^{\theta k}
           \exp\left(\frac{C(h+1)^\theta}{1-\theta}\right).     \tag{6}
\]

For example if \(h\to\infty\) with \(h\le k^{d+o(1)}\),
\(d\ge1\) fixed, then

\[
       \gamma\ \le\ \liminf a_{k,h}^{1/k}
       \ \le\ \limsup a_{k,h}^{1/k}
       \ \le\ 4(\gamma/4)^{1/d}.
\]

In particular there is equality for \(d=1\). Strict growth
below four at the limiting fixed horizons would imply strict
growth below four at **every polynomial horizon**. These bounds
concern entire families of rows. They give no subexponential
bound on the number of packed descriptions.

### Proof of the gap

At z one the [slow crossing count](rank-release-speed.md#many-disjoint-starts)
and [growth record estimate (7)](rank-release-renewal.md#slow-rank-crossings-and-finite-activation)
give

\[
  4^{-k} a_{k,h}\ \le\
   C(h+1)(k+1)^C\exp(-c\sqrt{k}\exp(-C\sqrt{\log(h+2)})).        \tag{7}
\]

Indeed take a row covered in times zero through h. Begin a
first-cover witness one tick before it, ending by tick \(h+1\)
of that witness. Apart from \(4^{k+1}e^{-\Omega(\sqrt k)}\)
possible endpoints, there is a constant-level group giving
\(\lfloor\sqrt{k+1}/10\rfloor\) marker moves within the witness.
Apply the cited crossing estimate with \(T=h+1\). An endpoint
and its elapsed time recover the row by invertibility, costing
the factor \(h+1\). This proves (7) and it holds at smaller z
by monotonicity.

The reciprocal determinant \(D(t)=t/A_h(t,z)\) has degree at
most \(h+1\). Moreover

\[
             |[t^k]D|\le a_{k,h},
\]

since \(-\log D=\sum_{j\ge1}t^j\operatorname{tr}(N_h^j)/j\)
has nonnegative coefficients. At \(t=1/4\) one has
\(D(t)\ge1/4\), by the Catalan sum
\(\sum_{k\ge0}C_{k+1}4^{-k}=4\).

Take
\(\epsilon=c_1(h+1)^{-1/2}\exp(-C_1\sqrt{\log(h+2)})\)
with \(C_1\ge C\) from (7) and \(c_1\) sufficiently small.
For \(0\le s\le\epsilon\) bound the change of D from \(1/4\)
to \(e^s/4\) by

\[
       \sum_{k=1}^{h+1}4^{-k} a_{k,h}(e^{\epsilon k}-1).
\]

Through \(k\le(h+1)^{1/3}\) this is \(o(1)\) by the same
Catalan sum. Above that cutoff \(\epsilon k\) absorbs at most
half the negative exponent in (7), leaving a sum tending to
zero faster than any power of h. Thus D stays positive.
For finitely many smaller horizons reduce \(c_1\), since each
D is positive at \(1/4\) and has no earlier positive zero by
the Catalan comparison. The first positive zero is \(1/\rho_h\).
This proves (5).

### Proof of interpolation

Instead of the strict records used for the matrix, split the
inverse gap list after each **weak** right-to-left record of its
first contact times without the index shift. These are pieces
whose last gap is uniquely latest within the piece. Their
heights, the last times, decrease weakly. All such lists work
by the same independence through a first contact. Write \(R_i(t)\)
for the series of single pieces of height i with the same weights
per gap and unit of slack. This gives

\[
     A_h(t,z)/t=\prod_{i=0}^h(1-R_i(t))^{-1}.
\]

Put \(r_i=R_i(1/4)\). Then
\(\sum_{i\le h}r_i\le\log 4\) and \(r_i\le3/4\) by the
Catalan bound. Also \(R_i(1/\rho_h)\le1\) for \(i\le h\),
by taking the limit from below. At
\(t=4^{\theta-1}\rho_h^{-\theta}\), Hölder's inequality gives

\[
   R_i(t)\le r_i^{1-\theta},\qquad
   \sum_{i\le h}R_i(t)\le (h+1)^\theta(\log 4)^{1-\theta}.
\]

Every factor has \(1-R_i(t)\ge(1-\theta)/4\). Take logs
of the product and bound \(-\log(1-x)\le x/(1-x)\).
Coefficient estimation at t proves (6).

For the upper exponential rate take any fixed \(\theta<1/d\)
then let it increase to \(1/d\). For the lower rate any fixed
h eventually fits. Its matrix is primitive because of the
down steps, the loop at zero and the jump from zero to h from
the packed pile followed by one particle at site h+1.
Hence (3) gives its spectral radius as the growth rate.
Take the supremum.

### A strict growth test using single jumps

Let \(P_k(v)\) be the total weight of jumps from v to \(v+k-1\).
Then

\[
        \gamma<4\quad\Longleftrightarrow\quad
        \limsup_{k\to\infty}\sup_v P_k(v)^{1/k}<4.
\]

One direction follows by repeating any jump of length k with
the necessary descents. For the other, allow any starting
state u and lists of jumps using the allowance rule, without
a height cap. Give each list weight \(4^{-k}\) times its label
weight, with k now its total gap length. Write B(u) for their
total weight. Then \(1\le B(u)\le4\) by unique decoding of
gap lists and the Catalan sum. In particular

\[
  \sum_{v\le u,k\ge1}4^{-k}P_k(v)B(v+k-1)
       =B(u)-1\le \tfrac34 B(u).
\]

Multiply each summand by
\(\exp(\epsilon k+\epsilon(v+k-1-u))\), with
\(\epsilon=a/L\) and a small positive constant a.
For \(k<L\) this costs a factor at most \(e^{2a}\).
Under the hypothesis \(P_k(v)\le\eta^k\) for large k
with \(\eta<4\), the modified tail is bounded by

\[
  \frac4{1-e^{-\epsilon}}\sum_{k\ge L}
           (\eta e^{2\epsilon}/4)^k=o(1)
\]

uniformly in u. Choose \(3e^{2a}/4<1\) and fix L large.
The modified one-step sum is at most \(\lambda B(u)\)
for some \(\lambda<1\). Iteration proves convergence of
the modified list sum. The state difference telescopes,
so for each fixed h all the lists in (3) starting at h
converge with length weight \(e^\epsilon/4\), at the price
of a factor \(e^{\epsilon h}\). Thus
\(\gamma\le 4e^{-\epsilon}\).

## Checks

    python3 -m unittest test_terminal_rank_transfer test_terminal_opposite

The tests compare first contacts with direct gap scans in both
directions through width nine, (1) with uncapped shortening on
passages of one through four turns through width ten, and the
labelled walks and weighted counts with direct enumeration
through width eight. For example \(\rho(N_8(1))>2.88\) by the
negative sign of \(\det(288I-100N_8(1))\).
