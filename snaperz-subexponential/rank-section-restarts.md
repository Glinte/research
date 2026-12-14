# Repeated packed openings at the head and in isolated intervals

Use inverse time on the packed lap with \(n\ge17\).
At the [sixteen-zero visits](rank-charge-head.md) \(S_j\)
record the excess \(c_j=x_0(S_j)-16\) and the **full** number
\(q_j\) of consecutive zeros immediately after the head.
Write \(A_j=(c_j,q_j)\), cyclically indexed with \(S_0=0\).
Let \(H_q\) be the time to erase \(1^q\) under the ordinary
sweep followed by deletion of a terminal one.

## Two-sided constraints on the actual visits

There are integers \(d_q\) for \(16\le q<n\) such that at
**every** occurrence with \(q_j\ge q\),
\[
 \begin{split}
 S_{j+d_q}-S_j &= H_q-451,\\
 A_{j-r}=A_{j+r}&=A_r\qquad (1\le r\le d_q).
 \end{split}                                                    \tag{1}
\]
The following rows use the [known erasure times](erasure-front-counterexample.md#2-the-boundary-at-224).
Distances are measured in visits, including the cyclic return.

| Minimum q | \(H_q\) | \(d_q\) | Possible distances to the next visit meeting the threshold |
|---:|---:|---:|---|
| 16 | 451 | 0 | 1 |
| 32 | 2323 | 4 | 5 or at least 8 |
| 64 | 439773 | 935 | 936, 1867, 1870 or at least 1871 |

A visit with \(q_j\ge64\) also fixes the next **935 entire
site-17 section masks**, counting its own. This follows by
restarting the [forced opening](rank-section-connector.md)
as shown below. The last forced visit letter in (1) is one
farther than the last guaranteed complete mask.

For example, at width 41 the only visits with \(q_j\ge32\)
are numbered \(0,5,10,806,811\) out of 816. At each such
visit the four neighbors on **either** side, read outward, are
\[
                 (2,17),\ (2,16),\ (2,16),\ (2,17).
\]
In particular the lower spacing bound five is attained away
from the packed root.

## The local reset

More generally use any Catalan trajectory of width m, and let
\(Z(t)\) count the zeros immediately following its head.
Write \(Y(t)=D X(t)\) for the [retimed ordinary trajectory](crossing-duality.md).
Then
\[
 Z(t)\ge q\quad\Longleftrightarrow\quad
                    Y(t)[:q]=1^q,\qquad 1\le q<m.             \tag{2}
\]
Indeed, starting the crossing clocks at t, their first times
\(T_i\) reaching level zero are the prefix masses of Y. Each
\(T_i\ge i\). Suppose the first \(i-1\) sites after the
head are empty and the head is h. On tick \(i-1\) from this
start the advancing pile is \(h-i+1\ge1\). Site i has kept
its support. At tick i the mass strictly before i is
\(i+(h-i+1)[X_i(t)>0]\). Thus \(T_i=i\) precisely for an
initially empty i, proving (2) by induction. This also meets
the initial clock condition of the forced opening theorem.
In particular its cut bounds apply anew on the first q sites
regardless of the initial h. On the initial advancing ramp
only the pile size depends on h. This proves the assertion
about masks using \(q=64\).

**Nesting.** Suppose \(Z(t)\ge q\). For \(0<s<H_q\) put
\(u=G^s(1^q)\), using the ordinary eroder G. Then
\[
       Z(t+s)=\text{number of leading ones in }u,\qquad
       H_{Z(t+s)}\le H_q-s,\qquad Z(t+s)<q,                    \tag{3}
\]
where \(H_0=0\).

By [prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling),
u is a nonempty prefix of \(Y(t+s)\). The only issue is
when u itself consists of ones. In that case the last step
must have made a deletion, since any swept row ending in a
one loses its last site. Just before this step the balanced
prefix had length \(|u|+1\le q<m\). The next pile was positive
by the Catalan inequality. At the boundary the provisional
terminal one therefore became a pile of at least two on the
full row. Hence even in this case the leading run ends
exactly where asserted. The eroder applied to the smaller
all-one prefix empties no later than u. This proves (3).

Consequently every reset of depth at least q forces the
**same** next \(H_q-1\) letters Z, copied from the packed
opening of any width greater than q. The intervals
\([t,t+H_{Z(t)})\) are disjoint or nested. On the packed lap
\(H_{n-1}\le p\), since a positive return before then would
contradict the last inequality in (3).

## From nested intervals to the spacings

The head resets to one after each positive Z and increases
by one on the remaining ticks. Thus (3) determines the full
visit letters strictly inside the reset interval, including
their times. Write \(d_q\) for their number. Each visit
starts its own interval of length at least 451 inside this
interval, including the starting visit with its threshold q.
At the last tick of the interval the eroded row is a single
one, so Z is positive. But Z is zero from offset 451 of
the last visit until the next visit, by the
[section response](rank-charge-head.md#two-marked-charges-per-visit).
It follows that the interval ends exactly 451 ticks after its
last visit, proving the time formula and forward half of (1).

For the other half take \(t=S_j\), \(h=16+c_j\) and
\(v=h-n-t\). The packed [rank reflection](crossing-duality.md)
gives \(x_0(v)\ge h\). The prefix of length \(q_j+1\) has
mass h on row \(t+1\) since all \(q_j\) sites were initially
empty. Reflect the threshold \(h+1\) on this prefix to v.
It fails there as well, so \(x_0(v)=h\) and \(Z(v)\ge q_j\).
For \(h=n\) this already follows from the total mass.
The same operation back gives \(Z(v)=q_j\). This reflection
fixes the root and reverses the order of the visits. Indeed
the difference of the reflected times of successive visits
is \(-466-c_j\). Thus \(A_{-j}=A_j\), which proves (1).

The [finite checks](rank_section_restarts_tests.py) read the
two templates from the width-65 opening and verify the
displayed values of \(d_q\). Two centers of equal threshold
q have distance \(b>d_q\) by (3). When \(b\le2d_q\), the
intervening copies meet in \(2d_q+1-b\) letters. That suffix
of \(A_1\cdots A_{d_q}\) must read the same in both directions.
For q equal to 32 the positive palindromic suffix lengths
are 1 and 4. For 64 they are 1, 4 and 935. This gives
the stated exclusions.

## A shorter word with the same complexity up to polynomial factors

Use \(g(U)=\max(1,\max_k N(U,k)/k)\) for ordinary nonwrapping
factors. Allowing cyclic wrap adds at most one. On the linear
list of visits after the root and before its return keep the
first available letter \(A_j\), skip the next \(d_{q_j}\),
then repeat. Call the retained word V. Then
\[
      g(A)\le\operatorname{poly}(n)g(V),\qquad
      g(V)\le\operatorname{poly}(n)g(A).                       \tag{4}
\]
In particular the head score is at most
\(\operatorname{poly}(n)g(V)\) by the section response.
There is no need to charge separately for describing a
dictionary of opening words, even when \(H_q\) is exponential.

Here is a general proof for this and the variant below.
By the [phrase bound and balanced concatenations](local-history.md#4-bounding-the-number-of-phrases),
a word of length at most \(4^n\) has a binary grammar of
height \(O(n)\) and size \(\operatorname{poly}(n)g\). Conversely
each binary grammar gives a linear bound on g by counting
factors crossing rule seams.

For each possible letter \((c,q)\) its expansion consists of
that letter followed by the **first** \(d_q\) letters of the
list after the root. This prefix ends at a retained block
boundary. Indeed apply (3) at the root with the smaller
threshold q. Every retained block starting in the prefix
ends inside it. In particular every block used in this
expansion has strictly smaller size than \(1+d_q\).
Construct the expansions in increasing order of size. Take
the corresponding prefix of the grammar for V, using the
number of retained letters that fill those \(d_q\) positions.
Replace the terminals by their already constructed expansions.
A copy of the input grammar and one prefix extraction per
letter suffice, so this is polynomial in n times its size.
Finally expand V itself and prepend the root. A nonroot block
cannot cross the return since it cannot contain a reset of
depth \(n-1\) in its interior.

For the converse parse each input grammar node starting at
its own left edge. Keep its retained letters and how far the
last block would extend past the node. At a join, skip this
overhang into the right child. If it covers the entire right
child, keep the left parse and reduce the overhang accordingly.
Otherwise the skipped portion ends at a boundary of the
independent right parse. This is exactly nesting, since every
block starting under the overhang ends under it. Append the
remaining suffix of the right parse with its own overhang.
A suffix cut can use at most one new join per level, keeping
height at most the original height by pruning the discarded
leaves. Thus this direction costs at most a polynomial in n
times the original grammar size as well.

## The same reduction inside each source

A source at site i is a maximal interval with \(x_{i-1}=0\)
and \(x_i>0\). Its profile bit is \([x_{i+1}=0]\), using
exterior zero. For the [individual profile criterion](rank-transfer-seeds.md)
the following observations suffice.

At each tick of a source let h be its current pile and z the
number of successive empty sites on its right, using exterior
zeros. Keep the letter
\[
      L=H_{\min(h-1,z)}.
\]
Use L equal to one instead when \(h=1,z>0\).
The positive letters give exactly the ones of the profile.
Starting at the first tick, keep each encountered positive L
and jump ahead by L ticks, advancing one on zeros. Pair each
kept letter with the number of zeros passed since the previous
jump or the beginning. Omit the final run of zeros. Use the
same rule on the packed head from tick one until just before
the return, calling that record \(V_0\).

For any collection of individual sources let B be the largest
g of their records and \(V_0\). Then the head ratio and all
their individual profile ratios are at most
\(\operatorname{poly}(n)B\). Thus in the individual profile
criterion it suffices to bound B over the long sources in
place of both head and profile ratios. The endpoint prediction
requirements there remain. Neither those nor subexponential
growth of the records are proved here.

To see this, at a source start take the first Catalan component
of the suffix, ending just before its first negative surplus,
or the whole suffix if balanced with no earlier negative.
It has some width m and evolves autonomously throughout the
source by [isolation](rank-transfer-components.md#an-isolated-block).
If \(m=1\), the special case gives the constant one profile.
Otherwise \(\min(h-1,z)\) is precisely the zero count of
this component after its head. If z reaches \(h-1\) then
the first h piles are a packed root and a further zero
would force the first negative surplus immediately. If z
is smaller, the first positive successor lies inside the
component. So (3) applies even at interior starts of every
source, with clipping at its end.

Each kept positive H expands to itself followed by the
first \(H-1\) tick letters of the packed list after time
zero. Every gap of skipped zero letters has length at most
n, since the current pile increases by one each such tick.
Reinsert these gaps by substitution. The prefix construction
in (4) now applies in tick units using the grammar of
\(V_0\). Only a final clipping and at most n trailing zeros
are needed for a source. The root bit profile also gives the
head pile history with its bounded counter for successive
zeros.

The [literal parser](rank_section_restarts.py) checks recovery.
At width 41 the section parser retains 799 of 815 nonroot
visits. This illustrates how few visits can be saved on a
specific lap despite the large guaranteed neighborhoods.

    uv run --frozen pytest -q rank_section_restarts_tests.py
    uv run --frozen python rank_section_restarts.py 21 26 31 34 36 42
