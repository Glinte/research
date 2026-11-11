# An exact subtraction passage and a modular linear connection

There is a certified weighted first-return identity inside the nine-cell
four-one-prefix dynamics whose endpoint, in explicit coordinates, is a
Fibonacci toral map up to a common sign. It also transports a gcd and
an indefinite quadratic congruence. This identifies one long passage
between two different sections. Closure under further returns is open;
the theorem is not a conjugacy of the whole Snaperz orbit.

Implementation: [nine_prefix_four_subtraction.py](nine_prefix_four_subtraction.py).

## 1. The exact first return

Use H(z)=(1,1,1,1)||z and the [nine-cell core](nine-prefix-four-controller.md)
K: positive-headed, non-bulk suffixes with at least two coordinates below
seventeen. For integers u,v>=9 and b>=35, set

    X(u,v,b)=(4u+2,b,4v+1,6,13),
    S=4(u+v)+b+22,                 # suffix mass
    q=min(u,v)-8,
    L=3S+71.

The positive first K return from H(X) has suffix endpoint

    u<v:   (b+4u-30, 4(v-u)+32, 4u+4,       2,14),
    u>=v:  (4v+1,    4(u-v)+36, b+4v-31,    2,14).

Its exact readouts are

| Branch | Ordinary sweeps | Terminal-one visits | H returns |
| --- | --- | --- | --- |
| u<v | qL+5S+4u+125 | 18q+32 | 12q+21 |
| u>=v | qL+4S+61 | 18q+23 | 12q+15 |

The head-one count is four times the H count. In particular, terminal
visit parity is exactly the comparison bit [u>=v], including equality.
No midpoint query is needed for this passage.

```python
from nine_prefix_four_subtraction import first_return

edge = first_return(100,153,497)
assert edge['endpoint'] == (1,1,1,1,867,244,404,2,14)
assert edge['elapsed'] == 437268
assert edge['terminal_visits'] == 1688
```

## 2. Proof of first-return minimality and readouts

First consider the unbounded box a>=37,b>=35,c>=36. From the suffix
(a,b,c,6,13), eleven H returns reach

    (26,2,a-1,b+4,c-12).

Their total clock is 3(a+b+c)+99=3S+42, with sixteen terminal visits.
All eleven H endpoints have exactly one coordinate below seventeen.
The certificate executes 44 symbolic head-one returns, retaining the
entire unbounded box, excludes an earlier H visit within each block,
and checks every intermediate small-coordinate predicate. Thus the
entrance contains no positive K return.

For X(u,v,b), the entrance is

    (26,2,4u+1,b+4,4v-11).

The twelve-H controller lap at small mode (position 1,value 2) translates
by (4,0,-4,4,-4). Its guards are (26,0,36,35,24), clock L=3S+71, and
terminal count eighteen. The guard formula gives exactly

    1+min(floor((4u+1-36)/4),floor((4v-11-24)/4))
      = min(u,v)-8 = q

safe complete laps. Their final point remains outside K.

If u<v, the point after q laps is

    (4u-6,2,33,b+4u-28,4(v-u)+21).

The last free coordinate is at least 25. A ten-H partial lap gives the
stated endpoint, clock 2S+4u+83 and terminal count sixteen. The exact
symbolic certificate applies to the larger whole box

    (A,2,33,D,E), A>=30,D>=43,E>=25,

and proves no K visit before its tenth H return.

If u>=v, the point after q laps is

    (4v-6,2,4(u-v)+33,b+4v-28,21).

A four-H partial lap gives the stated endpoint, clock S+19 and terminal
count seven. Its certificate holds on the whole box

    (A,2,C,D,21), A>=30,C>=33,D>=43,

and proves that the fourth H return is the first K visit. When u=v,
both lap guards fail, but this four-step exit occurs before the other
ten-step exit. Adding entrance, complete laps and partial lap gives the
table. Construction and arithmetic have polynomial cost in log(S+2).

## 3. Integer subtraction coordinates

At the source, introduce three positive integers

    (r,s,t)=(4u,4v-2,b-33).

At the target suffix (A,B,C,2,14), use

    (R,S',T)=(A-3,B-34,C-4).

The endpoint formulas become

    r<s:  (R,S',T)=(r+t,s-r,r),
    r>s:  (R,S',T)=(s,r-s,s+t).                    (1)

Equality r=s is impossible for these source congruences. Both maps
preserve the positive total

    N=r+s+t=M-61,

where M is the total nine-cell mass. Their integer matrices are
unimodular. In particular they preserve gcd(r,s,t). In original suffix
coordinates this gives the exact transported identity

    gcd(4u,4v-2,b-33) = gcd(A-3,B-34,C-4).

This gcd belongs to the specified source and target coordinate charts;
it is not asserted to be a globally conserved Snaperz statistic.

## 4. A single modular matrix behind both branches

Let (x,y)=(r,r+s), so 0<x<y<N. At the target use
(x',y')=(R,R+S'). Define

             [ -1  1 ]
    B_0 =    [  1  0 ].

For r>s, (1) gives (x',y')=(y-x,x)=B_0(x,y). For r<s, it gives

    (x',y')=(N+x-y,N-x) = -B_0(x,y) mod N.

Thus both endpoint branches are one linear map on (Z/NZ)^2 after
identifying (x,y) with (-x,-y). The sign selects the representative
with ordered positive coordinates. The source/target coordinate charts
are explicit, so this is an algebraic identity, not a resemblance fitted
from orbit data.

The inverse matrix is the Fibonacci companion

    B_0^-1 = [0 1; 1 1],

and

    B_0^2 = [2 -1; -1 1] = [1 1; 1 2]^-1.

The latter is the inverse of the usual Arnold cat-map matrix. The
cat-map/Fibonacci relation is standard; see
[Nance, sections 1–2](https://arxiv.org/pdf/1111.2984). The Snaperz chart
identity above is proved independently here. No period theorem from
that literature is being transferred to an unproved global conjugacy.

One further consequence is the quadratic sign law. For

    Q(x,y)=x^2+xy-y^2,

direct expansion gives Q(B_0(x,y))=-Q(x,y). Common negation does not
change Q, so the physical source-to-target passage satisfies

    Q(x',y') = -Q(x,y) mod N.

Both this congruence and gcd(N,x,y) are exact transported readouts.
They offer concrete consistency conditions for extending the coordinate
charts to subsequent sections.

## 5. Verification, evidence toward closure, and the missing step

The [audit](results/nine-prefix-four-subtraction.json) verifies 432
ordinary first-core returns, including the equality boundary and both
terminal parities. It also checks 7600 positive-triple instances of the
modular identity beyond the physical source congruences. Five binary
examples with u,v of roughly 1000 bits agree with the separate general
controller, producing roughly 2000-bit clocks. Their proof evidence is
the unbounded entrance, guarded-lap and partial-lap certificates; those
enormous ordinary trajectories are not replayed. Five focused tests pass.

A bounded recurrence probe gives a specific next target. Starting at
X(100,153,499) and X(1000,1531,4999), the first further visit to the X
source section occurs after 102 core returns, with parameter updates

    (u,v,b) -> (u,v-u-2,b+4u+8).

These are two exact finite computations, not a uniform transformation
theorem. X(100,28,499) has no X-section return within the probe's explicit
1000-core-return cap. That cap gives no nonreturn or complexity conclusion.

The next proof target is a closed family of such section charts with
exact transition clocks and terminal parity. In particular, certify the
102-return branch on an unbounded parameter domain and account for its
other branches. The matrix identity for the first passage alone does
not authorize repeated matrix powering as a Snaperz endpoint algorithm.
The source and target sections have different fixed suffix coordinates,
and the intervening dynamics and weighted readouts still need closure.

This result neither places X on a canonical orbit nor computes a complete
nine-cell period. The growing-width subexponential objective remains open.

```sh
python nine_prefix_four_subtraction_audit.py
python -m unittest test_nine_prefix_four_subtraction test_nine_prefix_four -q
```
