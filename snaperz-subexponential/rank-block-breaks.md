# One ordinary total and one boundary suffice

Take a nonempty spatial block \([l,r)\) on the packed lap, with no
restriction on its width. Let \(P_j(t)\) be the total before site j
at inverse tick t, from the packed root, and \(S=P_r-P_l\). Write
g for the maximum number of distinct k-factors divided by k over
positive k in one lap, without wrapping. Choose **either** endpoint
\(i=l\) or \(i=r\).

**Theorem.** With an absolute constant,
\[
       g(P_l,P_r)
          \le O\big((n+1)^2\,(g(P_i)+1)\,(g(S)+1)^3\big).
                                                               \tag{1}
\]
Here the left side scores one joint word. The right side needs
only two separate scores. The cost is **linear** in the score at
the chosen endpoint. In particular a subexponential ordinary
total score and one subexponential endpoint score suffice to
control both endpoints together. For a block of width \(o(n)\)
this bounds every individual site's score in the block by
\(\exp(o(n))\) via [strip replay](rank-block-mass.md#three-scalar-observations).
The growth of the total scores on packed laps remains open.

The proof uses the [two directions of time](rank-block-anchor.md)
as separate coordinates. When a joint history first differs from
another, at least two coordinates must show a difference nearly
simultaneously. This lets us count branches in the tree of
prefixes, with no assumption that the coordinates have short
periods.

## How many words can branch at a given length?

Use cyclic factors throughout the proof. Let \(N(d)\) denote
the number of different d-factors of a periodic word and let
\(E=\max_{d\ge1} N(d)/d\). We have \(g\le E\le g+1\), by
counting starts across the seam or all starts for lengths
exceeding the period. Put \(N(0)=1\) and
\[
                     B(d)=N(d+1)-N(d).
\]
Call a d-factor special if it admits at least two different
next letters. Its contribution to B is its number of possible
next letters minus one. For every d we have
\[
                           B(d)\le 18E^2.                       \tag{2}
\]

This is a periodic version of the bound on branching for
linear factor complexity. For background see the discussion
of Cassaigne's theorem in
[Subword complexity and decomposition of the set of factors, section 3.1](https://arxiv.org/pdf/1406.3974#page=5).
We give a direct proof with the constant used here.
The cases \(d=0,1\) are immediate.
Choose \(\lceil d/2\rceil\le m<d\) with \(B(m)\le 3E\) by
summing the increments up to d. Every special d-factor ends
in a special m-factor z. For each d-factor with this suffix,
of its b possible next letters keep at least \(b-1\) which
preclude another occurrence of z starting at any distance
from 1 through \(\lfloor m/2\rfloor\) after this occurrence.

Indeed a repeat at distance a in this range requires a to
be a period of z and forces the next letter to be \(z[m-a]\)
in zero-based indices. All such periods force the same letter.
For two of them a and c the letters at \(m-a,m-c\) both equal
the one at \(m-a-c\).

Fix z. For each retained d-factor and next letter take a
witness occurrence. Read windows of length \(d+m\) beginning
zero through \(\lfloor m/2\rfloor\) places before its start.
These windows are all distinct. Equal windows with different
offsets would give two occurrences of z at the forbidden
distance, and equal offsets identify the d-factor and letter.
There are therefore at most \(2N(d+m)/m\le6E\) retained
extensions per z. Multiplying by the at most \(3E\) possible
suffixes proves (2).

## Counting first disagreements

Consider periodic readings \(X_1,\ldots,X_b\) and output Y
on the same ticks. The output may be their joint word. Use
cyclic scores \(E_i\) for the readings and D for the output.
Fix an integer \(h\ge0\) and a nonempty list of ordered pairs
of distinct readings. Require two properties.

* When two output words from different starts first disagree
  at offset \(d\ge h\), for some listed pair \((i,j)\) the
  two readings of \(X_i\) first disagree at d and those of
  \(X_j\) first disagree at some offset in \([d,d+h]\).
* For each listed pair and every \(k\ge1\), knowing the first
  k letters of \(X_i\) and \(k+h\) of \(X_j\) leaves at most
  \(C_{ij}\) possibilities for the first k letters of Y.

Then
\[
       D\le O\left((h+1)\sum_{(i,j)}
             C_{ij} E_i E_j \min(E_i,E_j)\right).               \tag{3}
\]
The constant is absolute. For joint output it is enough that
after h agreeing letters one further coordinate always disagrees
within h ticks of the first, with the corresponding pairs
permitted. Any ambiguity bound using equal lengths remains
valid when the second reading is extended.

To see (3), count children of special output factors at depth
\(d\ge h\). Each child has a sibling. Use one start witnessing
each and apply the first requirement. For the chosen pair the
length-\((d+1)\) factor of \(X_i\) extends a special d-factor,
giving at most \(2B_i(d)\) choices. The length-\((d+h+1)\)
factor of \(X_j\) has a special prefix of length in \([d,d+h]\).
It has at most \(2\sum_{e=d}^{d+h}B_j(e)\) choices. Indeed
specify its **last** such special prefix and its next letter.
All further letters up to the required length are forced.
Consequently
\[
    B_Y(d)\le 4\sum_{(i,j)} C_{ij} B_i(d)
                                 \sum_{e=d}^{d+h} B_j(e).
\]
Sum from \(d=h\) through \(k-1\) for \(k>h\). Use (2) on
whichever coordinate has smaller E and telescope the other.
Each increment of the second reading occurs at most \(h+1\)
times and \(k+h\le2k\). The initial count, including \(k\le h\),
follows from \(N_Y(k)\le C_{ij} k(k+h)E_i E_j\) for any
listed pair. For \(h=0\) start with the empty word. This proves
(3).

For example, for a letterwise relation in three words where
any two letters determine the third, take joint output,
\(h=0\) and \(C_{ij}=1\). This gives a cubic bound in the largest
individual score even if the alphabets have no arithmetic.

## Clock hypotheses

The rest of the proof also applies to any two periodic integer
words \(0\le P_l\le P_r\le n\) on a common period under the
following assumptions. Allow an arbitrary integer c, shared
by both words, such that for every integer u and threshold a
\[
              [P_j(c-u)\ge a]=[P_j(u-n+a)\ge a].
\]
Set \(L(t)=t+n-P_l(t)\) and \(R(t)=t+n-P_r(t)\). Require
both clocks to be nondecreasing. At ticks with \(R(t)<L(t)\)
require \(R(t+1)\le L(t)\), and at equality require
\(R(t+1)=R(t)+1\). For the packed lap these facts follow from
[threshold retiming](rank-clock-waves.md#one-comparison)
with \(c=0\) and the [inverse flux](rank-block-reflection.md#reconstructing-the-block).
Thresholds outside \([1,n]\) are automatic.

## Orienting the block

For the application of (3) use \(h=n+1\). At each endpoint
choose the following three readings indexed by q. Write t
for the physical inverse tick at that index.

| Endpoint | t | \(A(q)\) | \(U(q)\) | \(V(q)\) |
|---|---:|---|---|---|
| l | \(q\) | \(P_l(t)\) | \(S(t)\) | \(S(c-t)\) |
| r | \(-q\) | \(P_r(t)\) | \(S(t)\) | \(S(c-t-n)\) |

Write F for the cyclic score of A and E for that of U. The
cyclic score of V is also E by reversal and translation.
Take the joint word of all three as Y. Its score bounds the
joint score of both endpoints by subtraction or addition.

Threshold retiming gives the following two rules.

1. \(V(q)\) is determined by A and U on \([q-n,q]\).
   For the left endpoint count ranks \(1\le a\le n\)
   inside the block at tick \(t-n+a\), testing each rank
   at its indicated tick. For the right endpoint use
   \(t+a\). Both endpoints at those ticks are known.
2. \(U(q)\) is determined by A on \([q-n,q]\) and V on
   \([q,q+n]\). For each rank a use the indicated test
   and sum the successful tests.
   \[
   \begin{array}{c|c|c}
       i & v & \text{test}\\ \hline
       l & V(q+n-a) & A(q)<a,\quad A(q-v)\ge a-v\\
       r & V(q+a)   & A(q)\ge a,\quad A(q-v)<a+v
   \end{array}
   \]
   Indeed in both cases \(v=S(c-t-n+a)\). At l, testing
   \(P_r(t)\ge a\) is equivalent by retiming to
   \(P_l(c-t-n+a)\ge a-v\), thus to \(P_l(t-v)\ge a-v\).
   At r, testing \(P_l(t)<a\) gives \(P_r(t+v)<a+v\).

In particular, given length k of each of A and U, at most
\(nE\) possibilities remain for the joint factor, by supplying
the first n letters of V. Given length k of A and \(k+n\)
of V, at most \(nE\) remain by supplying the first n letters
of U.

## Recovering the chosen endpoint

The remaining rule recovers A on \(0,\ldots,k-1\) from
U there, V on \(0,\ldots,k+n-1\) and the short seed A on
\([-n,0]\). All coordinates are relative to the chosen start.

Write \(L(t)=t+n-P_l(t)\), \(R(t)=t+n-P_r(t)\) and mark
\(R(t)<a\le L(t)\). Both clocks are nondecreasing. By the
[column identity](rank-block-reflection.md#columns-between-two-clocks)
each column a is marked for a single interval of length
\(S(c+1-a)\), from its entry when L reaches a up to but
excluding its departure when R reaches a. Indeed the condition
\(R(t)<a\le L(t)\) places rank \(t+n-a+1\) between the two
prefixes at t and hence, by retiming, at \(c+1-a\). As t
increases this rank runs through all integers exactly once.

At l use [forward replay](rank-block-anchor.md#from-short-starts-to-long-factors).
Initially the seed gives the entry of each marked column
and V at index \(a-1\) gives its duration. R advances by
the number of departures at the next tick if the block is
nonempty, and by one if empty. U then gives L. Every newly
marked column has known entry and its duration again comes
from V.

At r replay **backwards** in t. The seed gives \(R(t)\)
from the initial tick through n ticks later, so the first
departure of every initially marked column is known. Indeed
each leaves by tick a since \(R(a)\ge a\). Subtract its
duration to find its entry. Now move from t to \(t-1\).
If \(S(t-1)>0\) then \(R(t)\le L(t-1)\) by the forward
increment bound. Thus every column entering at t is still
marked at t. Subtract their number from \(L(t)\) to get
\(L(t-1)\). If \(S(t-1)=0\), use \(L(t-1)=R(t)-1\)
by the empty-block rule. Obtain \(R(t-1)\) by subtracting
\(S(t-1)\). Every column newly marked on this backward step
has departure t, so its entry follows by subtraction again.
The duration \(S(c+1-a)\) is V at index \(n+1-a\) in absolute
q coordinates. At any tick with a marked this lies between
\(q+1\) and \(q+n\), since \(t<a\le t+n\). The index shifts
by the same amount as q when taking a relative origin.

In either orientation, after supplying the seed there is no
remaining choice of A. Hence the ambiguity for the ordered
pair \((U,V)\) is at most \((n+1)F\).

## Applying the branch count

At a first joint disagreement \(d\ge n+1\), V cannot be the
only coordinate differing there by rule 1. If both A and U
differ there take \((A,U)\). If only A of these two differs
there, V must differ by \(d+n\) by the replay rule. Indeed
restart at index \(d-1\) where the A seed agrees and use
the common U through d. If only U of the two differs at d,
V must differ by \(d+n\) by rule 2. Thus the listed pairs
suffice.

The ambiguity bounds for \((A,U),(A,V),(U,V)\) are
\(nE,nE,(n+1)F\), respectively. Formula (3), with
\(\min(E,F)\le E\), now gives \(O((n+1)^2 F E^3)\).
Returning to nonwrapping scores proves (1).

## Checks

The [replay and first-disagreement test](test_rank_block_breaks.py)
checks both threshold rules and both clock directions for every
block and starting tick through width 13. It changes the origin
so that the reflection uses a shifted c, and compares all pairs
of starts to check the required first disagreements.

    python3 -m unittest test_rank_block_breaks
