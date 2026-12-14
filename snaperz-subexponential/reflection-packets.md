# Independent pairs give exponentially many symmetric terminal gaps

A packed period counter can follow a [path of two involutions](peak-gap-pair.md)
until one fixes its input. Even the second involution alone has at least
\(2^{\lfloor n/4\rfloor-1}\) explicit fixed inputs at physical width
\(n\ge4\). They have short, exactly known return clocks. The associated
cycles are erodible, have both root colors zero, and belong to the
paired sectors when \(n\) is even. At most two inputs in the whole
family can belong to the packed lap, including the known starting end.

Imposing the section with head above \(R\) followed by \(R\) zeros
leaves at least
\[
 2^{\max(0,\lfloor n/4\rfloor-\max(1,\lceil R/4\rceil))}
\]
inputs for \(0\le R<n\). The exponent is linear even for \(R\)
a fixed fraction of \(n\) below one. This rules out listing all
such candidates as a subexponential strategy. It gives no lower
bound on the path from the packed end to its own other end.

## Construction and clocks

Number sites from zero. Choose any subset of the indices
\(1\le j<\lfloor n/4\rfloor\), and let \(r\) be its size. Form \(y\)
with head \(a=n-2r\), a pair \(1,1\) at sites \(4j+1,4j+2\) for each
chosen index, and zeros elsewhere. Write \(A\) for the ordinary sweep,
\(I=A^{-1}\), \(D\) for [particle retiming](family-reversal.md) and
\(K=D A^{n-1}\) for the terminal-preserving reflection. Define
\[
      x=I^r y,\qquad d=n-1+r.
\]
Then
\[
 Kx=x,\qquad (A^t x)_{n-1}=0\quad (-d<t<d),\qquad
 (A^{-d}x)_{n-1}=(A^d x)_{n-1}=1.                    \tag{1}
\]
The following direct algorithm gives \(A^d x\).

1. Start with the empty row. Visit the chosen indices in increasing order.
2. At \(j\), append enough singletons to reach width \(4j\), then
   apply two ordinary sweeps.
3. Finally append singletons to width \(n\).

The result is \(v\Vert(1,1)\). For \(E=D_{n-2}A_{n-2}^{n-2}\)
and \(T_2\) the first positive return of \(E v\Vert(2)\) to terminal
two at width \(n-1\), we have
\[
                T_2 E v=v,\qquad s_2(Ev)=2n-3+2r.       \tag{2}
\]
Choosing no indices recovers the packed root and its all-one endpoint.
At \(n=8\bmod16,\ n\ge24\), choosing just \(4j=n-8\) gives the center
of the [exceptional wall family](wall-reflection.md#the-short-approach).
Thus these short initial gaps can occur on very long cycles.

## Symmetry

The row \(y\) is Catalan. If \(v_0>0\) pairs remain at or after their
next starting site \(4j+1\), then \(n-4j\ge4v_0\). Just before that
pair the prefix mass is \(n-2v_0>4j+1\). There is also strict slack
at all other proper nonempty cuts. At even widths the head is even,
the pairs are staggered and good, and the final site is zero. To impose
the section require \(4j\ge R\) for all choices. The first pair then
starts beyond \(R\), and the head exceeds \(R\) by the same slack
bound. All rows have the root colors by their first four cells.

Write \(y=(a,z)\). The tail \(z\) is a [parked forest](reflection-fixed-points.md)
whose only nonempty components are two singletons together. Since
preceding masses are even and each component has period two, \(Dz=Iz\).
The tail starts in zero. With \(Jw=A(w+e_0)\), creation gives
\[
 D y=J^a(0,Dz),\qquad J(0,Dz)=(1,z).
\]
Each remaining injection leaves the leading one intact and applies
\(J\) to its tail. This is precisely what happens to the tail as
\(y\)'s head counts down from \(a\) to one. Hence
\(D y=A^{a-1}y\), giving \(K I^r y=I^r y\) by reversal.

At even \(n\) this also gives an \(H=I D\) fixed row at \(A^{n/2-1}x\).
At odd \(n\) there is a \(D\) fixed row at \(A^{(n-1)/2}x\).
The phase shifts are common to the entire family.

## Why the large pile reaches the last site

Mark the head and use [inverse time](giant-activation.md).
With an empty right neighbor the mark moves right and loses one
unit. With an occupied right neighbor and empty left neighbor it
waits and gains one unit. An absent left neighbor counts as empty.

Write \(w\) for the prefix strictly before the mark. On an advance
the new prefix is \(B w=I(w\Vert1)\). Indeed the inverse gate at
the mark leaves one behind. On a wait with empty left neighbor
the prefix becomes \(I w\). In both cases the prefix stays balanced.

Until reached, each selected pair alternates between \(11\) and
\(20\), since the gaps between them stay empty. When the mark reaches
site \(4j\) after previous advances and even waits the pair is \(11\).
The next two ticks change it to \(10\) and \(00\), with the mark
waiting. We check that its left neighbor is empty for both ticks.

The relevant induction uses the empty prefix or a staggered prefix
ending in zero with penultimate cell at most one. After **four**
advances the new prefix has suffix \(c,1,1,0\) with \(c>0\). It is
again staggered. After two optional waits it is still staggered,
with suffix \(0,0,0\). This handles skipped choices too.

For the empty input \(B^4 w=(2,1,1,0)\). Otherwise \(I w\) ends in
zero by the penultimate bound, so
\[
 B^2 w=I^2 w\Vert(2,0).
\]
Put \(u=I^2 w\), again staggered and ending in zero. Then
\(I(u\Vert(2,0))=I u\Vert(1,1)\). Applying the remaining append
and inverse gates gives
\[
                B^4 w=I(I u\Vert2)\Vert(1,1,0).
\]
The displayed inverse prefix ends positive since its input ends in
two. Staggering also follows directly since \(B^2\) on a staggered
row \(v\) is \(I(Iv\Vert(1,1))\), swapping sector twice.
Starting at suffix \(c,1,1,0\), an inverse sweep gives the last three
cells \(1,0,0\) and keeps the preceding cell positive. The next one
therefore gives \(0,0,0\), as claimed.

At site \(i\) before the next pair, with \(v_0\) pairs still to take,
the marked pile is \(n-i-2v_0\). For \(v_0>0\) this is at least
\(2v_0\) by the spacing bound above. For \(v_0=0\) it reaches one
exactly at the terminal site. Thus the whole induction is legal.
The first inverse terminal visit from \(y\) is at \(n-1+2r\), since
none of the pairs touches that site. Every site is activated by then,
so the row is [erodible](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row).
Shift by \(r\) ticks and use \(Kx=x\) to obtain (1).

## Reading the endpoint

At the inverse visit we have \(A^{-d}x=w\Vert1\). The [balanced-cut
reflection](peak-gap-reflect.md#two-words-sharing-one-particle) gives
\[
            A^d x=K(w\Vert1)=(D_{n-1}A_{n-1}^{n-1} w)\Vert1.
\]
By [reverse erasure](reverse-erasure.md) this reflection of the
prefix turns \(B\) into an append-one operation, and each wait \(I\)
into \(A\). This proves the three-step algorithm. In reverse erasure
of this endpoint, each selected \(j\) contributes exactly two paid
sweeps at width \(4j\), with all other actions free pops. Indeed the
two waits had terminal-zero input before reflection. Equivalently
the restored prefix at width \(4j\) ends in zero before each inverse
tick by the erasure conjugacy.

Apply one forward sweep to \(K(v\Vert(1,1))\). This is
\(D A^{n-2}(v\Vert(1,1))=E v\Vert(2,0)\), again by the balanced
cut. Now there are \(2d-1\) sweeps to the next terminal one. The
[two-return identity](peak-gap-pair.md#terminal-observations)
gives (2).

The choices give distinct endpoints by their reverse erasure records.
They also give distinct centers. Their distance to the first positive
terminal recovers \(r\), then \(A^r x=y\) identifies the sites.
The restriction of \(K\) to any one of these cycles is time reversal
around its center. At most two phases can be fixed, since they solve
\(2t=0\bmod p\) there. Thus for \(b\) eligible indices there are at
least \(2^{b-1}\) different cycles and at least \(2^b-2\) foreign
centers. Even at fixed \(r\) there are \(\binom br\) different queries
with exactly the same return duration.

The [constructors](reflection_packets.py) take quadratic work or
less per row. Run the literal forward and inverse checks, reverse
codes, terminal return tests and wall comparison with

    python3 -m unittest test_reflection_packets
