# Exponentially many rank endpoints with subexponential site histories

There are Catalan rows of unbounded widths n whose primitive laps have

\[
   D\le 2^{O(\sqrt n)},\qquad J\ge 2^{\Omega(n)}.
\]

Use the [individual occupancy ratios](local-history.md) and
[distinct rank contact endpoints](rank-merge.md) on the specified
lap. Thus even a subexponential bound on every individual history
grammar can coexist with exponentially many full-width contact
endpoints. These examples have a permanent empty tail. The question
of either bound on the packed orbit remains open.

The [active joins](local-history-seams.md) allow many periodic
scanners to count as a single component to the rank algorithm.
Here each scanner advances a binary feedback shift register. The
different register lengths give a large least common multiple while
each physical site sees at most two scanners.

## 1. Four states with a common clock

Use the spacing 541, ordinary scan price \(1627+a\) for tape letter
a, and physical timing from sections 1 and 2 of the active joins
note. Encode two controller bits \((u,v)\) by register number
\(u+2v\) in the following list, with trailing zeros suppressed.

    2031101, 112202, 1132001, 121211

The [instruction table](local_history_feedback.py) specifies all
zero runs. The marker M is a four followed by 27432 zeros. Filler
F uses nine ones. An instruction \(E(c,h,x)\), with c and x bits
and \(0\le h\le2\), uses eight positive tape letters

    1, 1, 1, 1+x, 2-x, 1, 1, 1

and the nine zero runs of row \(3c+h\) of GAPS, starting and ending
with a run. F uses the ten zero runs of IDLE in the same way. Both
F and E have length 78306395 and mass nine.

M and F return the controller unchanged and emit themselves.
E emits \(E(c,h,u+cv)\) and changes the controller to

\[
  \begin{cases}
      (x,v) & h=0,\\
      (v,x+(h-1)v) & h=1,2 .
  \end{cases}
\]

Bit arithmetic is modulo two. For a tape of length \(L=m+1\)
write \(i=542m\). All sites after \(i+12\) stay empty. Site \(i+12\)
is zero except for the marker with input \((0,0)\), when the same
fifteen runs of 48 ones as in the active joins note occur. Every
site from \(i+2\) through \(i+12\) is used during this marker.

These are finite identities. The function certificate checks all
\(4(2+2\cdot3\cdot2)=56\) cases. The [scan verifier](local_history_seams.py)
applies the ordinary sweep to at most twelve sites per positive
letter, checking every physical tail sample. For each zero run
it checks that the current register is Catalan on its mass of at
most nine and finds a return within 500 sweeps. Thus \(z\) zeros
take \(1627z\) sweeps modulo that return and produce no terminal
hits. Only the run lengths require large constants.

## 2. A scanner of period \(T(2^d-1)\)

Fix \(r\ge3\). For each \(3\le d\le r\) take a primitive binary
polynomial

\[
     P=X^d+\sum_{j=1}^{d-1} c_j X^j+1.
\]

Here primitive means that multiplication by X modulo P cycles
through every nonzero vector. To see existence, the \(2^d\)
distinct roots of \(X^{2^d}-X\) in a splitting field form a field
by the Frobenius identity. Its nonzero elements have a generator.
Indeed, multiply elements of maximal order for each prime power
part, obtained by powering elements whose orders contain those
parts. The product has order b equal to the lcm of all orders, so
every nonzero element solves \(X^b=1\) and there can be at most b
of them. The generator generates the field too, hence its minimal
polynomial has degree d and works. One can find P by trying the
monic constant-one polynomials and testing the orbit of one in
\(2^{O(d)}\) work.

Store coefficients in order \(u,x_1,\ldots,x_{d-2},v\), low first,
initially the vector for one. The controller holds \((u,v)\).
The tape starts with M, then has \(E(c_j,h_j,x_j)\) for
\(1\le j\le d-2\) in order, then \(r-d\) copies of F. All \(h_j\)
are zero except \(h_{d-2}=1+c_{d-1}\), using integer addition here.
By the table, one tape turn sends the vector to

\[
    (v,u+c_1v,x_1+c_2v,\ldots,x_{d-2}+c_{d-1}v).
\]

This is multiplication by X modulo P. Every scanner has

\[
 \begin{aligned}
   L &=27433+78306395(r-2), & C &=4+9(r-2),\\
   N &=543(L-1)+C+10,       & T &=1627L+C
 \end{aligned}
\]

for tape length, tape mass, physical width and turn time. The scan
code is injective at the marker. At the intervening inactive
sections its head is one, and four occurs just once on the tape
and is always re-emitted. Hence a physical return requires a whole
number of turns and the primitive period is \(T(2^d-1)\).
The vector for X guarantees an active marker once or more per lap.

## 3. Full-width contacts

Join the scanners in order \(d=3,\ldots,r\) by the
[three-sweep identity](local-history-seams.md#3-active-joins).
Retain \(i+13\) sites each, append all the discarded zeros at the
end and offset successive marker starts by \(i+2\). The common
turn time ensures the alignment holds forever. In detail the
right scanner has header 220 at marker offsets \(10+3j\) for
\(0\le j<540\). The required starting values of j are
\(37h+v\) for \(0\le h<15,\ 0\le v<16\), at most 533. These
follow from the terminal runs on the left starting at marker
offsets \(i+13+111h\), with the first joining gate one tick
earlier. Thus each run uses sixteen complete interactions. Each
changes only the last site on the left and the first two on the
right, raises prefix masses during the change, and restores the
isolated predictions after three ticks. This gives a Catalan lap
of width \(n=(r-2)N=\Theta(r^2)\).

Write \(L_r=\operatorname{lcm}_{3\le d\le r}(2^d-1)\).
The primitive period is \(p=T L_r\). Indeed, clipping the last
site of the first scanner to one recovers its isolated trajectory.
Any period therefore preserves the timing of its outgoing
interactions. At a time outside an incoming interaction one can
likewise recover the next scanner, so inductively all isolated
periods divide the joint period. Their lcm suffices by construction.

Each retained site is used in every \(H=T(2^r-1)\) consecutive
rows. The incoming change leaves the marker start untouched and
the outgoing change keeps the last site positive at each hit.
If a rank cut stayed free for H output rows then the particle to
its right would be fixed, leaving the preceding site empty
throughout. This contradicts the site coverage. Each disjoint
H-tick block therefore supplies a first endpoint for all cuts.
These are distinct by primitivity, and the first particle stays
at site zero so normalization identifies none. Consequently

\[
      J\ \ge\ p/H = L_r/(2^r-1).
\]

The same blocks have distinct starts, so this also lower bounds
the [adaptive statistic](rank-cover.md) \(M_b\) at every margin
\(1\le b\le n/2\).

Each site is periodic with period dividing the lcm of
its scanner period and at most one neighboring period. The last
site change needs only its own marker schedule, and the first two
sites can also use the preceding schedule. Thus at any length k
there are at most \(T2^{2r}\) choices of starting phase per site,
giving \(D\le T2^{2r}\) even with cyclic factors. Reversing time
and omitting the initial state preserves the upper bound. Repeating
a single site period by doubling and adding a partial copy gives
a grammar of size \(O(T2^{2r}+\log p)\) per site.

## 4. An elementary lcm estimate

For \(r\ge4\), inserting degrees 1 and 2 leaves \(L_r\) unchanged.
For the arithmetic Möbius function \(\mu\), set

\[
   B_d=\prod_{e\mid d}(2^e-1)^{\mu(d/e)}.
\]

Then \(\prod_{d=1}^r B_d=L_r\). To check this at an odd prime q,
let f be the order of two modulo q and \(a=v_q(2^f-1)\).
The valuation of \(2^e-1\) vanishes unless \(f\mid e\) and is
\(a+v_q(k)\) at \(e=fk\). Indeed, raising a number congruent
to one modulo q to a power prime to q preserves the valuation
of its difference from one, and raising to q increases it by
one by the binomial expansion. Hence the divisor sum giving
that valuation has terms a at f and one at each \(fq^j\) for
\(j\ge1\). Inverting gives exactly those values for \(v_q(B_d)\).
Their sum through r is the largest valuation through r.

Inclusion-exclusion gives \(\sum_{e\mid d} e\mu(d/e)=\varphi(d)\).
Also \(\sum_{e\ge1} -\log_2(1-2^{-e})\le2/\ln 2<3\).
Thus \(\log_2 B_d\ge\varphi(d)-3\). At most
\(r^2\sum_{j\ge2}j^{-2}\le3r^2/4\) ordered pairs from 1 through r
have a common factor greater than one, using
\(j^{-2}\le 1/(j(j-1))\) for \(j\ge3\). By symmetry
\(\sum_{d\le r}\varphi(d)\ge r^2/8\). It follows that

\[
      \log_2 J \ge r^2/8-4r.
\]

The constants are large. At \(r=100\) the width is
408367117200196 and the exact lower bound \(p/H\) has 2946 bits.
The [checks](test_local_history_feedback.py) use compressed tape
instructions, literal scanner sweeps on short test tapes and
integer period arithmetic. Run them with

    python3 -m unittest test_local_history_feedback test_local_history_seams
