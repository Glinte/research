# An all-width exchange rotation chamber

For width N>=2 put

    c_N=(N-1)+(N-2)^2=N^2-3N+3,
    delta=(N-1,N-2,...,N-2,0).

There are N-2 middle coordinates in delta. On the invariant domain

    x=delta+u,          u_i>=0,                           (1)

exchange E acts by left rotation of u. Thus every primitive E period
in this chamber divides N. Exact endpoints, cumulative input-head sums
and terminal-one counts at binary E times follow in polynomial work in
N and the bit lengths of the mass and time, without period discovery.

This extends the rotation pieces of the [four-cell exchange
classification](four-cell-exchange.md) to all widths. It is a different
chamber from the earlier ordinary-sweep rotation chamber. Here the
generic E period is N; its separate exchange clock depends on mass.
Neither result supplies a canonical counter: c_N>N at every N>=4,
so (1) is empty on the canonical mass=width diagonal there.

Implementation: [exchange_chamber.py](exchange_chamber.py).

## 1. Follow the moving zero, then use saturation

Write x=(a,x_1,...,x_(N-1)). At N>=3, the conditions in (1) imply
a>=N-1 and x_i>=N-2 for 1<=i<=N-2. Starting E clears the head.
The first injection pulls x_1 into it, giving x_1+1 and a zero in
cell one. Each following injection advances this first zero by one
cell, leaving the already positive prefix unchanged.

Every intermediate original coordinate x_i, 2<=i<=N-2, loses one
unit immediately before this zero reaches it, and then is pulled
with an added unit into the preceding cell. Its final value is x_i.
Before the zero reaches the last cell, that cell receives N-3 pushes;
its subsequent pull adds one. Its transferred value is x_(N-1)+N-2.
The lower bounds ensure every stated push uses an input at least two.
After N-1 injections the zero is at the final cell. Further injections
increment only that cell. Hence

    E(x)=(x_1+1,x_2,...,x_(N-2),x_(N-1)+N-2,a-N+1).    (2)

Subtracting delta gives (u_1,...,u_(N-1),u_0), as asserted. For N=2,
the direct formula E(a,b)=(b+1,a-1) proves the same assertion with
delta=(1,0). Every rotated u is nonnegative, proving invariance.

If the least rotation period is d|N and M=sum(x), a full primitive
lap has accumulated input-head sum

    d(N-1)+(d/N)sum(u)=(d/N)(M+2N-3).                   (3)

For any duration, complete N-step turns and a prefix of the rotated
word give the same sum directly. The terminal coordinate at time t
is u_((N-1+t) mod N), so its occupancy-one count is equally direct.
These are observations at E boundaries, not a physical sweep history.

## 2. Exact counts and typical periods at large mass

Put S=M-c_N. The chamber has binom(S+N-1,N-1) states for S>=0.
The number of cycles of primitive period d is the nonnegative-necklace
number N_N(S;d), computed by divisor subtraction:

    d N_N(S;d)=binom(S/(N/d)+d-1,d-1)
                   -sum_(e|d,e<d) e N_N(S;e),           (4)

when d|N and N/d divides S, and zero otherwise. There is no sum up
to M. The number of all positive-head words is binom(M+N-2,N-1).
At fixed N the chamber occupies proportion 1-O_N(1/M).

More explicitly, for M>=c_N the proportion of all positive-head words
that are proved here to have primitive E period N is at least

    1 - (N-1)(c_N-1)/M - (N-1)^2/(S+N-1).              (5)

To prove this, the ratio of chamber states to all states is a product
of N-1 factors, each at least 1-(c_N-1)/M. Their product is at least
1-(N-1)(c_N-1)/M. A proper rotation period d forces u_0=u_d.
For a specified equality, combine those two equal entries into one
even entry; there are at most binom(S+N-2,N-2) possible words. A
union bound over at most N-1 proper periods gives the second error
term in (5), relative to the chamber count. Its ratio to the larger
full-domain count can only be smaller.

The lower bound may be negative for small mass, which is harmless.
It tends to one uniformly whenever M/N^3 tends to infinity. This is
a sufficient high-mass regime, not a claim about canonical inputs.

Let K_N^E(M) count all exchange cycles on positive-head width-N words.
For fixed N>=2 the chamber census and its O_N(M^(N-2))-state complement
give

    K_N^E(M)=M^(N-1)/N! + O_N(M^(N-2)).                 (6)

Indeed almost all chamber points have period N; the exceptional points
and all outside cycles change the count by at most O_N(M^(N-2)).
No assumption about periods of the complementary cycles is required.
In contrast, the earlier ordinary-sweep census has leading order
M^(N-2)/(N-1)!, so these two operators have different typical cycle
lengths even though both admit shifted-word rotation descriptions.

Four dedicated tests compare the formula with literal exchange on all
nonnegative rotation words through width eight and surplus six, audit
exact finite interval observations and necklace counts, and exercise
widths through 100 with 1001-bit coordinates and 5001-bit E times.

The [saved joint audit](results/exchange-classification.json) checks
92368 chamber states through width ten and surplus eight, including
1992 independently replayed finite interval summaries. It records
112360 reference exchange evaluations. Larger algebraic controls use
widths 4,17,69,100 and binary parameters; their census checks retain
exact integers. Together with the complete four-cell audit, all 56
related tests pass and all nine source hashes verify. Reproduce with
`python exchange_classification_audit.py`.
