# An erasure clock bound on at least a quarter of all widths

Let H_n be the erasure time of the all-one word O_n. For n>=1 set

    b(n) = max(0, min(n-15, 244838 + floor(log_2 n))),
    c(n) = max(0, floor(b(n)/2) - 2).

**Theorem.** For every N>=1,

    4 sum_(n=1)^N H_n >= 3 N^2 + N b(N) + 1,                  (1)

    #{1<=n<=N : H_n >= 2n + c(n)} >= floor(N/4).             (2)

The [canonical inequalities](erasure-front-counterexample.md) give
both bounds for the physical count T_n too. For the ordinary period
p_n, add n-1 to the pointwise lower bound except at widths two and
four. In particular at least floor(N/4)-1 widths have
p_n>=3n-1+c(n), since width two is below the H_n threshold.

The key is a relation across each jump. A short erasure at the end of
one plateau forces a long erasure on the next. No upper bound or
subexponential counting algorithm follows.

## 1. Two clocks at a positive marginal

Take an erodible native even word x=u||(1) of width m+1, in the
aligned good-pair sector, with H(x)>H(u)=t. Consider the final
singleton queue from the [record bound](clock-lift-records.md).
It receives the deletion record of u and stays nonempty through t.
The input begins with a one followed by pairs, stopping at an odd
time t. Indeed after the first deletion the residual prefix is
staggered of even width, so it empties after a whole number of pairs.

At time t let h be the head of the surviving queue Q, l its first
prime length, and R the sum of its reset heads after tick one through
tick t. The count of input ones through t is m. The head rule gives

    h = 2m+1-t+R,      l>=h>=2.

The rest of the input is idle. For h-2 ticks the first prime of Q
keeps length l. This follows from the [prime gate](prime-slices.md)
at head at least three. At least l more ticks are then necessary,
since at most one cell is lost per tick. Consequently

    H(x)-t = H(Q) >= h-2+l,
    H(x)+H(u) >= 4m + 2R + l-h.                              (3)

In particular, at every m>=1 with H_(m+1)>H_m, use O_(m+1)
as x. This is an even width by [paired erasure](paired-erasure-clocks.md).

## 2. Integrating across plateaus

The H_n are nondecreasing. By (3) at jumps and equality of both
sides of each summand estimate elsewhere, the sum S_N satisfies

    N H_N - S_N = sum_(m<N) m (H_(m+1)-H_m)
                <= sum_(m<N) (H_(m+1)^2 - H_m^2)/4
                 = (H_N^2-1)/4.                               (4)

The function b has increments zero or one and H_n>=n+b(n).
Through 15 the width bound suffices. The [small clocks](erasure-front-counterexample.md)
451, 2323 and 439773 at widths 16, 32 and 64 respectively suffice
through width 5376. Above 5376 use the uniform
[growing delay](clock-lift-growth.md). Its constant part alone
suffices through 10752, after which n-5376>=n/2.

If H_N<=2N, the right side of

    4 S_N >= 4 N H_N - H_N^2 + 1

increases in H_N on this range. Substituting N+b(N) gives (1)
since b(N)<=N. If H_N>2N use induction. The desired bound for
4 S_N increases by at most 6N-3+b(N-1)+N<=8N, and the actual
increase exceeds 8N. The base case N=1 is equality.

## 3. The margin in the jump estimate

For m>5376 at a jump put n=m+1. In the proof of the
[large record estimate](clock-lift-growth.md#records), the initial
window ends at tick 246317. There the queue has head 16 and has
received 1339 ones, so its reset sum is

    16 + 246317 - 1 - 2*1339 = 243654.

The following visible interval in that proof ends with at least
n/2 more ones still to arrive. Thus it ends before t=H_m.
Its **additional** reset sum exceeds (log_2(n-5376)-21)/2.
Both terms count toward R in (3). Therefore

    H_(m+1)+H_m-4m >= 2R
                    > 487287 + log_2(m-5375)
                    >= b(m) >= 2c(m)+4.                       (5)

Here m/(m-5375)<=5376 and b(m)>=4 in the stated range.

## 4. Counting widths

Call a width bad if H_n<2n+c(n). Up through width 15 the
[table](erasure-front-counterexample.md#2-the-boundary-at-224)
gives (2) directly. Widths 16 through 5376 are all good by the
same three small clocks and 2n+c(n)<=5n/2.

Consider a plateau of value t ending at m>5376 and let
t'=H_(m+1). Every bad width on the plateau is greater than
(t-c(m))/2. If any occur, their number is at most

    m - t/2 + c(m)/2 + 1 <= (t'-t)/4                          (6)

by (5). By telescoping, the number of bad widths **before** any
such plateau is at most t/4. Indeed at the start of the first
such plateau at most 15 are bad and t>=439773.

If N>5376 is bad, repeat the count on its partial plateau using
c(N). Adding all earlier bad widths gives at most

    t/4 + N - t/2 + c(N)/2 + 1 <= 3N/4

because t>=N+b(N) and b(N)>=2c(N)+4. Extending through any number
of good widths preserves (2). This proves the assertion.

The [integer bounds](clock_lift_density.py) take polynomial work
in log(N+1) and do not locate the good widths. Run
`python -m unittest test_clock_lift_density` to check (3) on
small positive marginals, the cumulative inequalities on all-one
clocks through width 63, and the arithmetic at larger widths.
