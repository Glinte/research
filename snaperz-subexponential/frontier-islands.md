# Independent Catalan factors in every color-one sweep

The [color-one barrier](query-costs-and-barriers.md) gives an
independent prefix and suffix. A
[surplus-one cut](surplus-profiles.md) can further split that
prefix in a particular parity sector. Here is a simultaneous
factorization for **all** color-one inputs. It uses no parity
restriction. The separator count can be linear in the width.

The [algorithm](frontier_islands.py) extracts a balanced scanner
core and g ordinary Catalan words, possibly empty. In ordinary
coordinates the core ends in at least g zeros forever. Insert a
word after each of those g zeros to obtain the original state.
The whole orbit is given by the same insertion at every time,
running each factor independently with the ordinary clock.
Hence primitive periods combine by least common multiple.

Let h be the width of the part of the controller retained in the
core, and q the number of positive queue labels. For a width n
input the core period is at most

    4 n³ binom(q+2h-1,h),                                    (1)

with the binomial taken as one at h=0. Thus the primitive period,
visit counts and arbitrary binary-time endpoint are computable in
subexponential time whenever **h and the largest extracted word
are both o(n)**. There is also a polynomial bound at occupancy five
for bounded controller mass, making the
[exponential construction at occupancy six](frontier-six.md)
sharp for this scanner architecture.

These results apply to the color-one subproblems of a general
counting procedure. The packed root itself has color zero.

## 1. Reading the physical state at successive offsets

Use the [section code](frontier-rotation.md) w of a physical
head-one state X, with A the ordinary sweep, I its inverse, J an
increment of the first entry followed by a sweep, and K the tail
triangle. Thus

    X = (1,w_0+1,I K(w[1:])),
    K(c || z) = (c,I K z),          R(a,v) = K^(-1) A J^a(0 || K v).

A Catalan word of width at least four has positive first entry.
After its initial head minus one sweeps, the first two entries
are one and a positive number. The code at that time has length
n-1 and mass n-2, so it has a first zero at some index i.
All indices in the proof start from zero. By the
[color criterion](query-costs-and-barriers.md#1-a-permanent-cut-from-the-three-cell-invariant)
the input is color one exactly when i>=2. Indeed the second
physical entry is then at least two and the third is positive
exactly when w_1 is positive. Both K and I preserve positivity of
the head. At code head a=w_0 the section return takes a+2 sweeps
and updates the code to (w_1,R(a,w[2:])). Positive passage in R
keeps the first zero at i.

We use the following pointwise refinement of the
[observable shortening](frontier-boxes.md#3-moving-the-terminal-observable-to-three-cells).
For every 2<=p<=i and v=w[p:],

    (A^(p+s) X)[p:] = J^s(0 || K v),             0<=s<=a,
    (A^(p+a+1) X)[p:] = A J^a(0 || K v).                      (2)

The offset p is the same at every section boundary. For p=2 the
first two sweeps pull the second entry then push into the new
zero. This gives (0,K v) starting at position two. The next a
sweeps perform the injections, and one sweep after the next
section start gives K R(a,v), proving the last identity.

To advance from p to p+1 write v=(c,z) with c positive. For
1<=s<=a the first displayed word on the right in (2) becomes

    (c+1,J^(s-1)(0 || K z)).

The last word becomes (c,J^a(0 || K z)). These give the first
a+1 tests at p+1. For the last test use (2) at p at the next
section start. The next code from index p is R(a,z), by positive
passage, so removing the initial zero gives K R(a,z) as needed.
This proves (2) by induction. Since the shifted intervals of
length a+2 form consecutive intervals, the tests cover every
ordinary sweep of a cycle.

## 2. Queue, controller and separators

First suppose the positive prefix has m>=1 entries above one.
If needed, take section steps until such an entry is at the head.
Each skipped one costs three sweeps. This takes fewer than i
steps, by the positive passage and the
[collision rule for a one](frontier-rotation.md#2-passing-positive-entries-and-meeting-a-zero).
The zero is interior in this case by the code mass. Write

    w = (2+x_0,1^k_0,...,2+x_(m-1),1^k_(m-1),0,x_m,K^(-1) Z).

Here each k_j is a nonnegative run length. Put d=|Z| and
q=number of positive entries of the queue x_0,...,x_m. By (2)
with p=i and s=2,

    (A^(i+2) X)[i+2:] = (0,Z).                                (3)

In particular Z is a suffix of a balanced Catalan state, so
every suffix of Z has mass at most its length. Put

    r = m+q-1,                  e = sum_j max(0,x_j-1).

The code mass gives d-sum(Z)=r+e. Parse Z from the left,
cutting at every new strictly negative record of the running
sum of entry minus one. The record-making entries are zeros.
Before each of them, since the preceding record, the word is
Catalan. The final part is also Catalan because the suffix bound
forces the final sum to be minimal. This gives r+e separators.

If q>0, extract the last r Catalan words, retaining the preceding
part W up to but excluding the first of their separators.

    Z = W || 0 || C_1 || ... || 0 || C_r,
    h = |W|,        sum(W) = h-e,           g = r.

W has the suffix bounds. Replace Z in the code by W followed by
r zeros. This defines the new core at the same section start.
Its width and mass both equal i+3+h+r. Indeed, the new code has
deficit one. Every prefix before the fixed zero has mass at least
its length, as does the prefix through x_m up to a possible
deficit of one. After x_m the suffix bounds on W with appended
zeros give the required prefix bounds. More explicitly, on a
word of fixed length and mass, the property that suffix masses
are at most their lengths is preserved by each sweep, its inverse,
K and K^(-1). A push into a suffix increases its mass by one only
when the previous site has at least two units, leaving room by the
bound one place to the left. Finiteness gives the inverse.
For K use the same test recursively on the tail. Thus all
nonempty code prefixes have deficit at most one. Decoding the
tail with I K and adding one at the code head gives a Catalan
physical word.

If q=0, extract **all** r+1 Catalan words, including the one
before the first separator. Use W empty, h=0, g=r+1=m and the
same replacement Z by r zeros. The mass and prefix argument is
unchanged.

## 3. Why the factors remain independent

Run the new core. One active scan consists of a section step at
a=2+x_0 and then k_0 steps at head one. The
[scan rule](frontier-unary.md#2-a-finite-ordinary-implementation)
rotates the k list, pops x=x_0, appends b, and updates the controller
by

    P = 4+3k_0,     y = A^(P-1) J^x(0 || Z),     b = y_0,
    Z' = A(y[1:]),       ordinary cost = P+x.                  (4)

A zero input gives zero output. A positive input gives positive
output since its first injection produces a positive head and
positivity persists. Thus the support of the queue rotates.

For q>0 perform (4) first on 0 || W of length h+1. During the x
injections the total mass never exceeds h+1, since x<=1+e.
Each increment changes only the whole-word suffix sum, so the
suffix bounds hold at every stage. Consequently all r trailing
zeros remain inert. The new controller without padding is a
length-h word with the suffix bounds, and the same mass equation
holds with the new queue. This proves the claimed form of the
core at every active boundary.

The last g zeros also persist **between** scans. Use (2) at p=i.
For the active step, writing f=x_m, the first two tests end with
I K(f,K^(-1) Z) and K(f,K^(-1) Z). These words have r trailing
zeros, since f<=1+e and the suffix bounds hold before padding.
The tests for 2<=s<=a end with J^(s-2)(0 || Z), followed in
the last test by A J^x(0 || Z). These were checked above. During
the k_0 inactive steps the residual triangle after the fixed zero
is an ordinary shift of J^x(0 || Z) by the same scan rule, so
the first two tests and the last test retain the zeros as well.
For q=0 the controller and all x_j are zero. Every test just
listed then has r+1 trailing zeros. This proves the assertion
for both values of g.

Now insert the g extracted words after the last g core zeros in
order. A core zero stays zero before the gate to its right.
A Catalan word after its isolated sweep ends in at most one and
its gate against the next zero is inert. Thus the insertion
commutes with every ordinary sweep.

To check the initial phases, take the extracted words at time
i+2 to be exactly those parsed from Z. This means inserting
I^(i+2) C_j at time zero. We verify the resulting state has
the original code. Its initial first and second entries give
the same w_0. One sweep gives w_1 in position two. For 2<=p<=i
the entry at position p+1 at time p gives w_p by (2).
This argument is inductive since the earlier positive entries
permit each successive use of (2). The test s=1 at p=i reads
x_m at position i+2. At s=2, (3) recovers Z, including all
inserted words and the separators. When q=0 the first insertion
is after the zero at position i+2 itself. This proves equality
of the codes and hence of the states. If reaching the section
cost t initial sweeps, apply I^t separately to all factors
before returning them.

One case remains. If the prefix is entirely ones, m=0, the
code is (1^i,0,v). Use core code (1^i,0), g=1 and h=q=0.
The core has section period one and ordinary period three,
with terminal zero by (2). The test at p=i, s=1 gives (0,K v)
starting at i+1. Thus the extracted word is K v at time i+1.
It is Catalan since it has mass equal to its length and obeys
the suffix bounds. The same insertion proof with offset i+1
applies, including the empty v case.

## 4. Counting and the occupancy threshold

The assembly is injective on the factors since their widths
are fixed. Let p_0 be the core period, p_j the periods of the
inserted words, and p their least common multiple. Empty words
have period one. The total terminal-one count equals the count
in the last inserted word multiplied by p/p_g, taking zero
for an empty word. The head-one count similarly comes from
the core with multiplier p/p_0. To query a binary time, reduce
it separately modulo each period and reassemble the endpoints.
The last word alone supplies the terminal count in a partial lap.

For m>=1 there are at most m(m+1) joint positions of the
spacing list and queue support. At any such position the q
positive labels minus one and the h entries of W are nonnegative
and sum to h. Thus their number of possibilities is at most
the binomial in (1). All active scans cost at most 4n by (4)
and the width and mass formulas. This proves (1).

If h=o(n), the logarithm of that binomial is
O(h log(2+n/h))=o(n) for h positive. Each extracted word of
size s has period at most its Catalan number, below 4^s for
s positive. The algorithm iterates each factor separately,
with polynomial overhead in n and the binary time length.
This proves the stated subexponential result even when a
large number of factors are present.

Suppose all occupancies are at most five. A popped label x
gives physical head 4+x after one sweep. Every label, including
the newly appended one, eventually reaches that position.
Consequently x is zero or one and the queue only rotates.
Now e=0 and W is Catalan, so in (1) the binomial can be replaced
by the Catalan number of h. The sum of h and all extracted
widths equals the initial controller mass u=sum(Z).
For m>=1 the full period is therefore at most

    4 n³ 4^u.

In particular bounded u gives polynomial periods and u=o(n)
gives subexponential periods. At occupancy six, even **uniformly**
bounded controller mass throughout a cycle permits exponential
periods by the [binary increment](frontier-six.md#4-explicit-binary-counter).

There is also a rate bound with arbitrary fixed occupancy B>=6
and controller mass at most u at all active boundaries. Let
rho>1 solve

    sum_(a=1..B-4) rho^(-a-2) = 1.

The q positive queue letters have total cost sum(a+2)<=n,
since n=i+m+sum(x)+sum(Z)+2, i>=m and q<=m+1. The sum of
rho to the negative cost over all length-q positive words is
one. Hence at most rho^n such words fit. Counting the whole
controller directly gives the upper bound

    4 n³ rho^n binom(n+u,u).

For B=6 and u=o(n) this is rho^(n+o(n)) with rho^4=rho+1.

## 5. Checks

```python
from frontier_islands import split

x = (1, 3, 1, 0, 0, 3, 0, 0)
plan = split(x)
assert plan.groups == ((3, 0, 0),)
assert plan.count().period == 35
assert plan.jump(10**65)[0] == plan.jump(10**65 % 35)[0]
```

Run `python -m unittest test_frontier_islands` for the
[exhaustive checks](test_frontier_islands.py) on all 2985
color-one states through width nine, including the degenerate
cases, phase alignment, exact primitive periods and visit counts.
