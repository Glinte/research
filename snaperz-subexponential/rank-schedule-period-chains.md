# One or two discharge marks for an entire chain

On the [visible episode list](rank-flux-tokens.md#results)
at any site take arbitrary gaps. Consider stretches with
\(u=T=1\), meaning right support at birth and just after
the drop. Recall that the length and reflected length are
\(m=a+b,\ m^*=a+h\), and I indicates multiple discharges.
The following rule can suppress many labels, especially
at odd widths.

1. Within each stretch skip the episodes with
   \(m=m^*=2\). On the remaining list link consecutive
   entries when the earlier one has \(m^*=4\) and the
   later one has \(m=4\).
2. In each resulting chain, including singletons, keep
   I only at the middle entry or the two middle entries
   for an even length. Use J zero at every other episode,
   including those outside the stretches.

**Theorem.** Label the first incoming hit of each episode
by \((u,Q,W,J)\) in the [edge notation](rank-flux-tokens.md#results).
J is zero for all silent episodes. Take C to be the maximum
of one and the number of distinct nonwrapping k-words
divided by k across those individual labelled edges and
all positive lengths k. From n alone FluxVisible computes
the first packed return, midpoint bit and pulse count in
deterministic \(\operatorname{poly}(n,C)\) bit work.

No label marking a chain boundary is needed. The bound
controls the full joint factor ratio of \((a,I)\), even
for words covering many distinct chains. The number of
marks can decrease without a corresponding decrease in C.
This gives no bound on its growth.

## A bit that passes through arbitrary gaps

At any empty tick take the bit
\[
             R=[x_{j+1}=1,\ x_{j+2}=0]
\]
with exterior zeros. It persists across consecutive
empty ticks of j by the [five-state calculation](support-constant.md#longer-gaps-and-changes-of-the-discharge-bit).
Indeed, with \(d=x_{j+1}>0\) and v the next support,
the right pile becomes \(1+dv\). When v is zero the
next site receives \(d-1\). When d is zero it stays
zero. Between two linked episodes no silent episode
is possible, since the right support is positive.

At \(u=T=1\) write \(R_-,R_+\) for the bits just before
birth and just after the drop. Then
\[
 \begin{split}
              m=4 &\ \Longrightarrow\ R_-=I,\\
            m^*=4 &\ \Longrightarrow\ R_+=I,\\
          m=m^*=2 &\ \Longrightarrow\ R_-=R_+,\ I=0 .
 \end{split}
\]

On a multiple the [amount formula](rank-visible.md#amounts)
forces \(a\ge3\), since the first right collision count
and final transfer are both positive. Thus both lengths
are at least four.

On a sole discharge the right site starts the episode
with \(1+dv\) and keeps this pile until it drops one
tick before the center. For \(m=4\) an incoming R of
one would make that site drop at once, too early. For
\(m^*=4\) the center sends three on its drop. If both
lengths are two, the right site must drop at birth of
the center, so the second right site is then empty.
Hence \(v=0\) implies \(d=1\). After that right drop
the second site is occupied precisely for \(v=1\),
and this bit persists through the central drop, which
sends one. Thus both R bits equal \(1-v\).

On a multiple with either length four, equality forces \(a=3\),
two discharges, one right collision before the first,
and final transfer one. At the first discharge the center sends h.
Between the discharges the right site has b occupied
ticks with left support present throughout. The right site
has pile \(1+dv\) at the central birth and must drop
there. The second right site is therefore empty at the
birth. It receives \(dv\), and is still occupied at the
start of the b ticks exactly for \(v=1\). Thus \(b=1\)
forces v zero and hence d one. This proves the first
implication. At the end of those b ticks that site
receives \(h-1\), with its support persisting across
the central drop. Thus \(h=1\) gives \(R_+=1\).
This proves all three assertions and shows that **I is
constant on each chain**, even though the skipped
entries between members have I zero.

## Synchronizing the two lengths

Call a grammar small when its size is polynomial in n
and C. Reflection exchanges m and \(m^*\) and u and T.
It reverses every chain and preserves the middle set.
Thus J is invariant under reflection. By the
[reconstruction](rank-flux-tokens.md#delete-all-silent-episodes-temporarily)
with J as a common field, the two readings
\[
          (a,m,u,T,J),\qquad (a,m^*,u,T,J)
\]
have separate small grammars on visible episodes. The
word I alone is also small from the right tick reading
as in the [schedule proof](rank-flux-multi.md#why-the-true-pairings-are-small).
A joint grammar of the two lengths has not been assumed.

Apply the [offset theorem with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
to a and I. Fix two length-\(2k\) words on these separate
readings whose central k-words have least periods above
\(k/8\), and consider occurrences at starts x and y
with \(|y-x|\le k/32\). There are only polynomially many
annotations of the a word by the two displayed readings.
In each grammar use the lowest rule containing the
occurrence. All starts in a rule must cross its seam.
Two such starts within \(k/8\) would give a forbidden
period on the central a word, so there are at most 17
starts per rule. Multiply the two counts.

Fix both annotations. At most four I words can occur
at x. Indeed outside \(u=T=1\), I follows from
\(Q=I\lor u,\ W=I\lor T\), with \(Q=[m>1],W=[m^*>1]\).
The skipped entries have I zero. The two length readings
locate all links of the chain list within the window.
Every complete chain has I equal to the OR of its J
values. At most one chain at either end can be truncated,
each with at most two choices.

For any one of these four words there can be only one
offset \(y-x\). Two distinct offsets place the same
central I word and its margins at a distance at most
\(k/16\) inside the same word at x, giving a forbidden
period. Hence the offset count is polynomial. The joint
ratio of \((a,I)\) is polynomial too. The
[last-discharge test](rank-flux-tokens.md#from-the-list-to-the-counter)
therefore succeeds in polynomial budget, and the score
already includes the three fields needed for all predictions
and the gap test. This proves the counting bound.

## Checks

The [checker](rank-schedule-period-chains.py) compares both
gap states with the actual piles on packed laps. It checks
I on each chain, marker reflection and recovery of the chain
bit. The counts below include only episodes with \(u=T=1\).
The last column counts members of a longest chain carrying
I one, excluding the skipped entries.

| Width | Episodes | Initial ones | Retained ones | Longest |
|---:|---:|---:|---:|---:|
| 25 | 1,160 | 275 | 251 | 10 |
| 29 | 5,838 | 977 | 881 | 3 |
| 31 | 92,964 | 11,867 | 9,915 | 550 |
| 35 | 184,817 | 17,465 | 16,273 | 73 |
| 37 | 382,993 | 40,673 | 37,173 | 91 |
| 39 | 835,225 | 85,393 | 77,657 | 205 |

At width 39 there are 424 chains carrying I one with
at least one skipped length-two entry between members.
At even packed widths all visible lengths are odd, so
the chain rule gives no extra deletion there.

    python3 rank-schedule-period-chains.py
    python3 rank-schedule-period-chains.py 35 37 39
