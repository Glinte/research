# A split survives a straight descent and ascent

Let Y be any rank in a legal [particle sweep](rank-history.md#result).
Suppose the positions of Y at times 1 through m are
\[
  h,h-1,\ldots,\ell+1,\ \ell^b,\ \ell+1,\ldots,h-1,h,
  \qquad d=h-\ell\ge1,\quad b\ge1,\quad m=2d+b .
\]
The superscript denotes b successive visits. There is no condition on
Y at time zero. If Z is the rank immediately after Y, then
\[
                         Z(0)=Z(m).
\]
This holds at either parity. It extends the
[two short oscillations](rank-peak-context.md#the-split-indicator-on-two-short-oscillations)
to arbitrary depths, bottom durations and concatenations.

## Consequence for peak and alignment checks

Join successive peaks at the same height h whenever the path from the
last visit of the first to the first visit of the second has the displayed
form. The split bit on the last stay of the first equals that on the
first stay of the second, provided both peaks have a stay. Indeed their
input times are 0 and m in the formula.

On any chain of duration-two peaks the split bit B is therefore constant.
If B is one all these peaks are free, and if B is zero no stay splits.
Hence no two peak stays on such a chain can bear opposite marks in the
[separation test](rank-separation.md), however many copies of a pattern
occur there. The intervening stays at the bottom are necessarily blocked.
This also gives one piece for the [peak partition bound](rank-peak-context.md#counting-changes-of-prediction)
on any subsequence of those peaks in an individual key. Longer peaks can
have different first and last bits, so the argument does not bound the
separation scale on arbitrary paths.

## The stronger statement

Write \(Z_j\) for the j-th follower of Y, starting at \(Z_1=Z\).
Use \(+\infty\) for an absent follower. The first \(b-1\) followers
exist. For one common bit \(\delta\),
\[
 \begin{aligned}
 Z_j(0)&=Z_j(m+1-j)=h+\delta &&(1\le j<b),\\
 Z_b(0)&=Z_b(m+1-b)
    &&\text{is }h\text{ if }\delta=0,\text{ and at least }h+2
      \text{ if }\delta=1 .
 \end{aligned}
\]
In particular a split at the entry when \(b\ge2\) requires exactly
\(b-1\) followers at \(h+1\) at time zero.

## Proof

On a left move a tied follower moves left too, and a separated one
stays still. Thus the tie is preserved in both directions. On a
right move the old follower must lie strictly ahead. A follower can
advance only from the updated site of its predecessor. In particular
\(Z(0)\ge h\).

**One bottom visit.** When \(b=1\), Z cannot be tied at time 1,
since the tie would persist through all left moves and prevent the
first right move. This rules out \(Z(0)=h+1\), which would force
\(Z(1)=h\). From \(Z(0)=h\) it must move to \(h+1\), remain there
while Y is below h, then drop to h at time m. From \(h+2\) or
higher it stays throughout, including the absent case.

**At least two visits.** Put \(a=d+1,\ c=d+b\), the first and
last bottom times of Y. The stays there must be J. The preceding
left move ended with a tie to the updated predecessor of Y, and
one tick of motion cannot create a gap of two. Each J restores
the tie, so this applies to all stays in succession. Consequently
\(Z(a),\ldots,Z(c-1)\) are all \(\ell\). The left moves give
\(Z(t)=Y(t)\) for \(1\le t\le a\) by tie preservation.
The right moves force \(Z(t)=Y(t)+1\) at \(c\le t<m\), starting
one step after \(Z(c-1)=\ell\) and using unit speed. Hence
\[
            Z(0)=h+u,\qquad Z(m)=h+v,\qquad u,v\in\{0,1\}.
\]
Write \(T=Z_2\). At the first tick \(u=0\) requires \(T(0)=h\),
since Z then stays by J. At the last tick \(v=0\) holds exactly
when \(T(m-1)=h\).

The positions just obtained for Z at times 1 through \(m-1\)
give the same valley with bottom duration \(b-1\). By induction
\(T(0)=T(m-1)\), including the possible absent case. Since
\(u=1\) implies \(T(0)\ge Z(0)=h+1\), it follows that \(u=v\)
and this is also the bit for the induction on Z. Its follower
identities give exactly the required times for \(j\ge2\), since
\((m-1)+1-(j-1)=m+1-j\).

## Checks

The [tests](rank_periodic_valleys_tests.py) check every such valley
on the packed laps through width 19. They also enumerate follower
histories for depths 1 through 5 and bottom durations 1 through 8.
These strips start with at most b followers in positions h through
\(h+3\). At rank b the outside tie can be chosen independently at
every tick. Both values of the bit occur for every tested shape.

    python3 -m unittest rank_periodic_valleys_tests
