# Site seventeen and replay from adjacent section rows

Use the packed inverse lap at width \(n\ge18\). Write
\(M_r(t)=[x_{r-1}(t)>0][x_r(t)>0]\) and let \(u_r\) be the
[signed charge](rank-clock-charges.md) at receiving site r.
Use cyclic factor ratios
\(g(W)=\max_{k\ge1} N(W,k)/k\), where N counts distinct cyclic
k-words. The [sixteen-zero section](rank-charge-head.md) has visit
times \(S_j\), excesses \(c_j=x_0(S_j)-16\) and lengths
\[
         S_{j+1}-S_j=466+c_{j+1}\le n+450.
\]
Here and below the index j advances one visit at a time.

**Site seventeen.** Take the 435-bit word
\[
          B_j=M_{17}[S_j+16,S_j+451),\qquad V_j=(c_j,B_j).
\]
Then the following scores bound one another up to polynomial
factors in n.

* The score of V in section time.
* The ordinary tick scores of \(M_{17}\) and of \(u_{17}\),
  each separately.
* The joint charge score of any group of sites from 1 through
  17 that includes 17. This covers the first
  [seven-site reading past the head](rank-charge-spectrum.md).

In particular, only a fixed number of bits per visit is needed
in addition to the excess. At even widths **217 bits** per visit
suffice. Below we give the exact input-output rules and a
counterexample to using just a neighborhood of ten excesses.

**Beyond seventeen.** Define \(Z_r(j)=x_{[0,r)}(S_j)\), the
first r piles at a section visit. For every \(17\le r<n\) put
\[
                w=\min(n,\max(r+451,2r-1)).
\]
Two consecutive \(Z_w\) letters determine the whole prefix
\(x_{[0,r)}\) and the mask \(M_r\) on their intervening interval.
The estimates below imply the equivalence of the following
asymptotic tests.

1. For every \(17\le r=o(n)\), \(g(u_r)=\exp(o(n))\).
2. For every such r, \(g(Z_r)=\exp(o(n))\).
3. For every such r, the **joint** tick word
   \((x_{[0,r)}, M_r)\) has score \(\exp(o(n))\).

The second test is a static observation of the reduced return
orbit. It keeps the excess and only \(r-17\) further piles.
These tests concern a sublinear prefix. Neither its growth bound
nor the extension to the bulk of the lap is proved here.

## A delimiter visible in the collision bit

Use offsets from \(S_j\), writing \(c=c_j, b=c_{j+1}\),
\(A=450+b\) and \(D=A+16\). The
[head calculation](rank-charge-head.md#two-marked-charges-per-visit)
gives the following evolution.

* Site 16 is born at offset 16 with pile c. Its left neighbor
  is empty through offset 450 inclusive from that birth. On
  these ticks the first sixteen sites have mass 16.
* Site 16 collides from the left on offsets 451 through A
  inclusive, dropping at A. It stays empty from \(A+1\) through
  \(D+15\). Hence site 17 is positive on \([451,A)\) and empty
  at A. This follows from the
  [inverse rule](local-history.md#1-enough-local-information):
  a positive site with positive left neighbor drops precisely
  when its right neighbor is empty.

Consequently
\[
        M_{17}[S_j+16,S_{j+1}+16)
             = B_j\,1^{b-1}\,0^{32}.                        \tag{1}
\]
Within B, if site 17 is empty, the Catalan bound at cut 18
forces \(x_{16}\ge2\). The next row has positive site 17.
Thus B has no adjacent zeros. Even for \(b=1\) the tick just
before A has a collision, since a zero at 450 would make site
17 positive at A. The zero runs of length at least 32 therefore
have lengths 32 or 33, and **start exactly at** \(S_{j+1}-16\).
They identify every section time without an auxiliary clock.

At offset 451 the pile at 16 is
\(1+x_{16}(450)[x_{17}(450)>0]\), using local offsets.
It stays at that value until the drop at A. Site 17 is positive
just afterwards exactly if the value exceeds one, and that
support persists until offset \(D+16\). Thus
\[
                         B_{j+1}[0]=B_j[434].
\]
At even width the [pair rule](support-alphabet.md#two-ticks-at-even-width)
forces A in absolute time to be even, because site 16 is positive
and 17 empty. Every \(S_j\) is therefore even and every odd offset
in B has a collision. Keeping the 217 bits at offsets 2,4,...,434
recovers B using also the previous visit. At arbitrary width one
can keep all offsets 1 through 434. This replacement changes the
section score by at most a factor two, using one extra letter.

## Recovering the charges

The incoming flux at 17 is \(-1\) on a collision. With 16
occupied and 17 empty it is \(x_{16}-1\), and with 16 empty
it is zero. Start at offset 16 with \(x_{16}=c\). On each B
tick replace it by \(1+x_{16}M_{17}\), then keep the result
through A. This gives all positive transfers h in the section.
There are none outside B and the single drop tick A.

For a positive transfer inside B, count the immediately
following consecutive ones in (1). The run ends by A since
site 16 stays occupied. For a positive transfer at A, skip
31 ticks with 16 empty, then count consecutive ones from
the beginning of the next copy of (1). Site 17 stays occupied
through the wait and its first subsequent noncollision ends
the run. In either case subtract h from the count to obtain
the charge at the transfer tick. The second count may use the
next drain length if the next B is all ones.

Thus three successive V letters determine one whole section
of charges through site 17. The first sixteen use the earlier
[head formulas](rank-charge-head.md). Choosing the initial
offset and at most \(k+2\) section letters bounds any joint
charge score under consideration by \(3(n+450)g(V)\). The
same bound covers \(M_{17}\). Conversely an aligned reading
of \(M_{17}\) starting at \(S_{j-1}+16\) for
\((k+1)(n+450)\) ticks identifies k letters beginning at j
using the delimiters. Hence
\[
                      g(V)\le2(n+450)g(M_{17}).
\]

For the charge alone, start at \(S_j\) with \(c_j\) and the
remaining left collision count \(y_{17}\) on the current run,
zero if empty. These determine the whole adjusted prefix
\((x_0,\ldots,x_{16},y_{17})\). The
[adjusted prefix recurrence](rank-prefix-input.md#exact-evolution-on-a-strip)
uses just \(u_{17}\) to advance this list, preserving the
support bit at 17. Thus we can read all visits, excesses and
B's along the way. A window of \(k(n+450)\) ticks suffices
for k letters, giving
\[
             g(V)\le(n+1)^2(n+450)g(u_{17}).
\]
Projection from any group including site 17 completes the
comparison.

### Identical nearby section data can hide different charges

At width 40 take section indices j=13 and 32 with the root
indexed zero. Their inverse times are 6094 and 15022. On
both visits the excesses from \(j-4\) through \(j+5\) are

    2 2 4 4 2 2 4 4 2 2

and the site-17 pile at visits \(j-1,j,j+1,j+2\) is always
one. Yet at offset 20 from the respective starts the charges
are **12 and 6**. This is a finite obstruction to that choice
of input data on actual packed laps. It does not exclude other
ways to reconstruct the missing bits.

## Reading deeper prefixes from the two ends of a section

Put \(d=r-17\). During the reverse drain there is an exact
region of known mask values. For \(0\le h\le b-1\), site
\(17+h\) is positive throughout \([451,A-h)\) and zero at
\(A-h\), whenever the site exists. For \(h=0\) this was proved
above. For the next h, the preceding site has positive left
neighbor and remains positive until its drop. Its own right
neighbor must therefore be positive up to the tick of that
drop, and empty on that tick. Induction proves the assertion.

If \(d<b\), on \([451,A-d]\) the mask \(M_r\) is therefore
\(1^{b-1-d}0\). The piles from 16 through \(r-1\) are constant
there, since at every transition internal to the interval they
and both neighbors are positive. The first sixteen sites at
offset v there are \((1+v-451,1^{15})\). If \(d\ge b\) the
specified interval is empty. In particular removing this forced
mask segment leaves **at most \(466+d\) bits** per visit.

For the first 451 ticks, inverse evolution for t steps needs
at most t extra sites on the right by the radius-one rule.
The prefix of length \(r+451\) gives all those readings and
the first r piles at offset 451. Use the preceding forced
region when available. There are at most \(15+d=r-2\) ticks
left, since \(D=A+16\). Run the ordinary sweep backwards
through this remainder from the **later** section row. One
ordinary sweep computes its first s outputs from its first
\(s+1\) inputs by the left-to-right gate order. Thus a prefix
of length \((r+1)+(r-2)=2r-1\) suffices for the r piles plus
the next support. In either direction use the full row if the
prefix bound reaches n.

For \(W_r=(x_{[0,r)},M_r)\), the two-row replay yields
\[
                g(W_r)\le2(n+450)g(Z_w)
\]
by reading \(k+1\) section letters and choosing one offset.
A k-word of \(W_r\) determines the incoming fluxes at r,
hence the charges except for at most \(n+1\) choices for
the last positive transfer. Only its eventual collision
count can be clipped. Thus \(g(u_r)\le(n+1)g(W_r)\).

Finally, at a section start all but \(r-17\) of the physical
prefix piles are specified by the excess. Supply the latter,
those remaining piles and the adjusted count \(y_r\).
The adjusted prefix recurrence driven by \(u_r\) gives the
subsequent section letters of \(Z_r\). Bounding the nonnegative
list of \(r-17\) piles by total mass n gives
\[
         g(Z_r)\le(n+1)^2\binom{n+r-17}{r-17}(n+450)g(u_r).
\]
For \(r=o(n)\) the binomial is subexponential and \(w=o(n)\),
proving the equivalence.

The [tests](test_rank_charge_seventeen.py) check the block
decoder on packed laps through width 40, the repeated excess
example, and the two-sided replay including a truncated
width-1,024 trajectory on the section returning to the root.

    python3 -m unittest test_rank_charge_seventeen
