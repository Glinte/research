# An arbitrary-width Snaperz family with a cyclic box-ball carrier

Use [triangular section codes](frontier-rotation.md). At physical
width n=i+4 consider all codes

    w = (a_1,...,a_i,0,e,f),      i>=2,    a_j>=2,    e,f>=0.

**Theorem.** [frontier_boxes.count](frontier_boxes.py) computes the
ordinary primitive period, the integer number of terminal-one visits
and the head-one return count in bit cost polynomial in n and the
binary length of the mass. This family includes interacting orbits
of unbounded width and mass. Its mass is at least 2n-6. The packed
root is outside it, so the growing canonical problem remains open.

```python
from frontier_boxes import count
from frontier_rotation import decode

code = (3, 10**120+2, 3, 10**120+2, 3, 2*10**120+2, 5, 0, 3, 0)
physical = (1,) + decode(code)
answer = count(code)
```

## 1. The queue

Put q=i+1 and x=(a_1-2,...,a_i-2,e). The section clock is 4+x_0.
The queue shifts, replacing the popped entry u=x_0 by b at the end,
and f by g. By the collision rules for R in the rotation proof,

    (b,g) = G_2 R(u,(f)),       G_j = K^(-1) A^j K.

At u=0 this is (0,f). For u>0, R gives (f,u) if f>0 and (u,0)
otherwise. G_2 on two sites adds two to the second entry modulo
the positive total, so

    g = (2-f) mod (u+f),        b = u+f-g.

In particular b>0 exactly for positive u. For f=1 the queue rotates.
For f>=3, a positive pop exchanges u and f-2. The support rotates
at every step and the list of positive entries followed by f-2
rotates at every positive pop. Hence at most q(q+1) individual
section steps suffice to find and count a primitive lap in these
cases. The all-zero queue is also immediate.

It remains to consider f in {0,2} with m>0 positive queue entries.
Use a bit c=f/2. Write each positive slot as

    x_j = lambda_j + 2v_j,       lambda_j in {1,2},    v_j>=0,

and put lambda_j=0 for empty slots. For u>0 the three possible
updates are as follows.

| Condition | New positive slot | New c |
| --- | --- | --- |
| c=1 | u+2 | 0 |
| c=0, u>=3 | u-2 | 1 |
| c=0, u<=2 | u | 0 |

Thus the lambda word rotates. On each positive pop the v values
in their current order take one [cyclic carrier](frontier-carrier.md)
tick. That theorem computes their primitive period P and the numbers
of idle ticks and pickups in polynomial bit cost.

## 2. Primitive section and ordinary periods

Let d be the least rotation period of lambda, r the number of
positive labels in its first d entries. The first return of the
section code requires exactly k=P/gcd(P,r) copies of those d steps.
Indeed any return must restore the lambda word, and one copy acts
by r carrier ticks. These two components determine the full state.

Set L=kd, B=kr, the numbers of head-one returns and carrier ticks.
Let U and N denote the pickup and idle counts over B ticks, given
by B/P carrier laps. The carrier mass C is c plus the sum of all v_j.
At a tick the moment sum(j v_j) on just the m active boxes changes by

    m v_0 - (C-c) + (m-1)(c-c').

Summing gives m sum(v_0)=BC-U, since the total number of incoming
ones equals the number of pickups. The complete primitive ordinary
clock therefore is

    4L + k sum(lambda[:d]) + 2(BC-U)/m.                      (1)

## 3. Moving the terminal observable to three cells

For a nonempty word y write t(y)=[last(y)=1]. Use K, A and J as
in the rotation proof and I=A^(-1). At a section step w=(a,w[1:])
the number of terminal-one visits is

    t(I K(w[1:])) + sum_(j=0..a) t(J^j(0 || K(w[1:]))).       (2)

The following shortening is an equality **after summing around a
lap**. Put v=w[2:]. The first term and the j=0 term can be taken
from the following section state, whose tail is R(a,v). Since
K R(a,v)=A J^a(0 || K v), those terms give

    t(J^a(0 || K v)) + t(A J^a(0 || K v)).

After one injection the old tail begins (w_1+1,0) followed by K v.
Further injections leave its positive head unchanged. Thus the
remaining j=1..a terms give indices 0..a-1 on the shorter tail.
The combined expression is

    sum_(j=0..a) t(J^j(0 || K v)) + t(A J^a(0 || K v)).        (3)

If v=(h,z) with h positive, the last term is t(K R(a,v)) which
equals t(I K R(a,z))=t(J^a(0 || K z)), by positive passage. Again
the terms j=1..a give indices 0..a-1 on z. Replace the j=0 term
by that of the following state. Its v part is R(a,z), so this
gives t(A J^a(0 || K z)). Hence (3) continues to hold with v
shortened to z. Repeating leaves v=(0,e,f).

The injection sequence in (3) now starts at (0,0,I(e,f)).
At j=1,2 the terminal is f. At j>=3 it is j-3. For the last term
the terminal equals f at a=2. At a>=3 it is a-2 if f>0, otherwise
zero. In the case f in {0,2} this reduces (3) to

    t(I(e,f)) + [a>=4] + [a=3 and f=2].

Replace the first term by its next value t(I(b,g)). This is one
exactly when either b=2 and g=0 or b>0 and g=2. In total a zero
slot contributes nothing. A pickup contributes two and a drop
contributes one. An idle tick contributes two for label two and
zero for label one.

Idle ticks are equally distributed across the m active positions.
To see this, repeat the complete lap enough times to restore every
individually tagged box. Each box then has as many pickups as drops.
The number of drops at a box equals the number of pickups at its
cyclic predecessor, so both counts are uniform. Each box receives
equally many ticks, proving the assertion. Divide by the repetition
factor to obtain the aggregate for the actual lap. Its terminal
count is exactly

    3U + 2 N count(lambda=2)/m.                              (4)

Run `python -m unittest test_frontier_boxes test_frontier_carrier`.
The [ordinary checks](test_frontier_boxes.py) replay every three-slot
queue with entries 0 through 6 and f from 0 through 5, plus longer
random queues. The binary-mass example above also checks agreement
at two different section phases.
