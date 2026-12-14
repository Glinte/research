# A fifth pair of shifts forced by the visible mark

Use the [simultaneous test](rank-visible-triangle.md#the-simultaneous-test)
on the even-width inverse packed lap, with the same windows,
shifts and changing bit vectors. At a receiving site j the
four masks are
\[
       A=M_j,\quad B=N_j,\quad C=M_{j+1},\quad D=N_{j+1},
       \qquad N_i(t)=M_i(-t).
\]
Let \(H_5\) be the maximum number of centers, at least one,
when the pairs tested in condition 2 are
\[
                       AB,\ AC,\ BC,\ AD,\ BD .
\]
Then for plain mask ratio E and
[visible-mark ratio](rank-visible.md) \(E_v\),
\[
                       E_v\le \operatorname{poly}(n,E)H_5 .
\]

In particular B and D must also move relative to one
another on exponentially many windows if the mark costs an
exponential factor at subexponential E. The two masks are
the reflections of A and C. Reading them together gives a
reflected episode list, with the original collision lengths
still unknown. The argument uses the common endpoints of A
and C to handle these missing lengths. It leaves CD untested
and gives no absolute bound on \(H_5\).

## The endpoint list

Write S for the support of j and U for that of its right
neighbor. On an occupied episode of S starting at g use a
for the initial number of ticks with A zero, b for the
remaining number with A one, and h for the initial pile.
Selection means \(a>0\), equivalently b even. Other episodes
are ordinary. The forward A mark goes on the first hit of a
selected episode if its predecessor was ordinary and
\(U(g)=1\).

Index the last ticks \(e_\ell\) of nonsingleton episodes,
equivalently those with \(b>1\). Endpoints are known from
either A or C with parity, by the
[left-tick rule](rank-single-even.md#what-c-alone-gives).
Use records \((e_{\ell-1},e_\ell]\). Define

* \(G_\ell=e_\ell-e_{\ell-1}\), the record length,
* \(F_\ell\), the A string of this record omitting its
  final run of b ones,
* \(X_\ell\), the mark bit of the final run,
* \(Y_\ell=U(g)\) at the birth of that run's episode.

The other runs in a record are singletons and have no mark.
Use three readings.

1. A gives \((F,G)\). The ratio of this word is bounded
   by \(L=\operatorname{poly}(n,E)\). Indeed the
   [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
   gives a grammar of that size for A. Locate endpoints by
   the pattern 110 with the endpoint on its second one.
   At each grammar join at most one complete new record is
   made from two partial records. Give it a name for its
   pair. This yields a grammar on the record list of
   polynomial size, bounding its factor ratio.
2. C gives \((G,Y)\). From F and G we know
   \(b=G-|F|\). Together with Y these suffice for X, using
   one preceding record to check the preceding run's parity.
3. **B and D together give \((F,X)\).** In increasing
   reflected coordinates every episode has a B run of
   length h and a reflected support interval of length
   \(a+h\). Locate nonsingleton reflected intervals by D,
   and add the singleton B runs. This gives every a, h and
   every intervening empty length, in original order. See
   the [reflected endpoints](rank-clock-opposite.md#a-tick-inside-the-reflected-run).
   In particular the reflected interval ends at
   \[
                          e+d+h-b,\qquad 0\le d+h-b\le n ,
   \]
   where e is the original episode end and d is the delay
   at its birth. The next interval has starting delay
   \(d+h-b\), explaining the unchanged empty lengths.

   To decide \(b>1\), keep every selected episode. For
   an ordinary episode, b is its reflected birth pile.
   Thus \(b>1\) exactly when U at the **next birth in
   reversed order** is positive, by the
   [ordinary transfer rule](rank-visible.md#why-the-mark-gives-the-birth-information).
   This is the D bit at the right endpoint in increasing
   reflected coordinates of the preceding original episode.
   Consequently we can index precisely the required records.
   Insert their empty lengths, a single one per intervening
   singleton and the final a zeros to get F. For X use
   \(h>1\) on the preceding ordinary episode by the same
   transfer rule in original time.

## Charging conflicts with a fixed relative BD shift

Use the [triangle counting proof](rank-visible-triangle.md#counting-by-the-shift-test)
with four templates. It suffices to charge one additional
greedy removal by \(\operatorname{poly}(n,E)k\) distinct
marked k-words per template group. Write \(u_W\in[0,k)\)
for the template coordinate of the start on mask W.
Fix the chosen candidate's \(d=u_D-u_B\). Remove all
candidates with difference \(d'=d\) or with
\(|d'-d|\) a period of B or D on the template interval
\([-8k,8k)\).

In these removals BD can always be read on **one joint
template** with relative shift d. For a period of D use B
at \(u_B\) and D at \(u_B+d\). For a period of B use D
at \(u_D\) and B at \(u_D-d\). Either choice works for
equality. Keep the two cases separate. All coordinates
needed within \(5k\) of the center \(x=t-u_A\) of a target
starting at t fit the period interval, before and after the
replacement. The shifts preserve parity.

For \(k<256n\) the separate A and C factor counts suffice,
so put \(r=k/256\ge n\). Bin the two offsets of C and the
joint BD template relative to A in bins of r ticks, at
constant cost. Relative to one reference center in a bin,
we now have the same A, C shifted by \(c_i\), and BD
shifted together by \(s_i\), where
\[
                 |c_i|,|s_i|<r .
\]
These agreements hold on \([-4k,4k)\) around each center.
If all \(c_i=0\), the common A and C suffice, giving
\(O(k)\) targets. Otherwise the endpoint indicator has
a positive period \(P\le r\) about the reference center
on \([-4k+2,4k-2)\), since it is common by A and shifts
by any nonzero \(c_i\) by C.

If there is no endpoint there, all target marks are zero.
Otherwise write w for the number of endpoints per period
and \(m=w\lfloor k/P\rfloor\). Every endpoint gap in the
interior is at most P. Index the first endpoint at or
after zero by 0. Take the record interval
\[
                         J=[-m,3m).
\]
It fits with room for neighboring records and the reflected
delays. Indeed each w consecutive records span P ticks,
so m consecutive records span at most k ticks. Conversely
any interval of length k contains at most \(m+w\)
endpoints, with \(w\le m/256\). Thus J includes all
records touching any target in \([0,2k)\) and their
predecessors.

Each shift \(c_i\) induces a constant shift \(\beta_i\)
on endpoint indices, since the endpoint lists match in
order. The common BD shift induces another constant
shift \(\alpha_i\) on the same list. Indeed the third
reading picks out the same ordered records, and matches
each endpoint to one between zero and n ticks later.
Translating the BD template therefore matches original
endpoints within \(r+n\) ticks of one another. The
record construction uses only complete episodes and one
neighbor, all available here since the endpoint gaps are
at most P. In particular
\[
                    |\alpha_i|,|\beta_i|\le m/8
\]
by counting endpoints over at most \(2r\) ticks.
With unsuperscripted letters taken from the reference,
we have throughout J
\[
 \begin{aligned}
     (F_\ell,X^i_\ell)&=(F_{\ell+\alpha_i},X_{\ell+\alpha_i}),\\
     (G_\ell,Y^i_\ell)&=(G_{\ell+\beta_i},Y_{\ell+\beta_i}).
 \end{aligned}
\]
The two index shifts of the reference itself are zero.

## Counting phases and tick offsets

Apply the argument of the
[three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
on J. If either index shift has at most \(2L+1\) distinct
values, fixing it and \(u_A\) suffices for the marked target.
Otherwise each difference of distinct \(\alpha_i\) is a
period of F on J in absolute value, and likewise for
\(\beta_i\) and G. This follows by matching two positions
to the same reference index. By closest spacings, the least
periods p of F and q of G on J satisfy
\[
                         a_0=\max(p,q)\le m/L .
\]
All \(\alpha_i\) are multiples of p and all \(\beta_i\)
are multiples of q. Indeed the shifts have magnitude at
most \(m/8\), and a repeated primitive block has distinct
rotations.

Length-\(a_0\) factors of \((F,G)\) on J distinguish both
starting residues. There are at most \(La_0\le m\) such
factors, among more than m consecutive starts. It follows
that
\[
 \operatorname{lcm}(p,q)\le La_0,\qquad
 \min\left(\frac p{\gcd(p,q)},\frac q{\gcd(p,q)}\right)\le L .
\]

Let \(\ell\) be the record containing the target start.
If \(q/\gcd(p,q)\le L\), fix the residue of \(\alpha_i\)
modulo q, with at most L choices. Fix also the shifted
record \(v=\ell+\alpha_i\). BD at v gives F and X from
that record onward. The residue gives G by periodicity.
Thus each of the \(G_\ell\) tick offsets inside the record
allows only one target. For a fixed residue these counts
as v varies form a rotation of the periodic G sequence.
All v lie between \(-m/8\) and \(3m/2\), so the sum of
these counts is \(O(k)\). Indeed start the rotation in
the first \(q\le m\) positions of J. The stretch fits
inside J and the sum of G over J is at most \(4k\).

If \(p/\gcd(p,q)\le L\), fix instead the residue of
\(\beta_i\) modulo p and \(v=\ell+\beta_i\). C at v
gives G and Y, while the residue gives F, including the
preceding record. Again each tick offset gives only one
target, and the sum of \(G_v\) is \(O(k)\).

The extra removal therefore costs \(O(Lk)\) targets at
large scales. The remaining greedy choices satisfy all
five pair tests, proving the bound.

## What must repeat in a surviving family

Take H centers passing the five tests, \(H>1\). On the
reference window the endpoints of nonsingletons have a
period at most \(2k/(H-1)\) by the
[AC argument](rank-visible-triangle.md#a-short-period-despite-the-changing-mark).
The **starts** of reflected nonsingletons in increasing
reflected coordinates have the same bound on their least
period on \([-7k,7k)\). Indeed B marks these starts by 011
with the start on the first one, and D recovers them by the
left-tick rule. At each center shift the origin by
\(-s_B^i\). B is now common and D has shifts
\(s_D^i-s_B^i\) of diameter below \(2k\), all distinct.
The reduced interval leaves room for both shifts and the
local tests.

There is a third repetition, between A and B. Index all
**ordinary** starts \(t_\ell\) on the reference A, keeping
the starts in \([-4k,5k)\) for the test. Write m for
their number. Between consecutive such starts record

* the number of selected episodes,
* the number of A zeros,
* if there are no selected episodes, the bit saying the
  second ordinary run has length greater than one.

This list of \(m-1\) letters satisfies
\[
        m\ge H,\qquad
        \text{least period}\le (m-1)/(H-1).
\]
There are H distinct integer translations \(\nu_i\) of
ordinary indices, with \(\nu_1=0\). Each preserves every
listed letter, allowing the translated copy to use the
larger reference window. Also
\[
                |t_{\ell+\nu_i}-t_\ell-s_B^i|\le n .
\]

To see this, each ordinary A start is a birth, and its
corresponding B start follows by the delay \(d\in[0,n]\).
All ordinary starts are identifiable on both words by
odd lengths. Thus the translated B starts match in order
with one constant index shift \(\nu_i\), and subtracting
the two delays proves the inequality. The margins suffice
even after allowing \(2k\) for the translation and n for
run lengths. The B reading counts the same intervening
selected runs by parity. It gives the same number of
zeros since every empty length contributes to both counts
and every intervening a contributes once to both. The
ordinary endpoints themselves have \(a=0\). The optional
bit is the test \(h>1\) on the first ordinary B run.
This proves the letter agreements.

Each tested mark in condition 3 uses a preceding ordinary
start in \([-k,2k)\). Its bit is determined by the length
of the corresponding B run. Equal index shifts would
therefore give equal vectors, so all H shifts are distinct.
Choose any one such preceding ordinary start. Its H
translated indices all lie in the test interval by the
delay inequality, proving \(m\ge H\). Positive differences
of index shifts are periods of the listed letters by
the common reference copies. The closest two shifts
give the claimed bound.
