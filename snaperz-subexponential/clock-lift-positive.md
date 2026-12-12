# Positive prefixes force a growing delay, even without balance there

Suppose a Catalan word y begins with k positive occupancies.
They can have arbitrary sizes. Write T=H(y) for its erasure time
and log* for the number of repeated base-two ceiling logarithms
needed to reach one.

**Theorem.** Uniformly in y and k>=1,

    T >= k + log*(k+25) - 5.                                  (1)

Here is a more precise integer version. Put K=10775540 and define

    F(1) = 9,
    F(u) = u+512          for 2<=u<=16,
           u+K            for 17<=u<141506,
           u+K+2^u        for u>=141506.

When T is finite, d=T-k satisfies

    T+1 <= F^(d+1)(1).                                        (2)

The use of a positive prefix allows arbitrary excess mass on it.
In particular the bound requires neither a balanced block of
singletons nor zeroes at specified cuts. The growth guaranteed by
(1) is very slow. This is a lower bound, with no fast constructor
for T.

## 1. Reflection turns a positive run into a deadline

The [particle reflection](crossing-duality.md) D satisfies

    (D y)[0] = length of the initial positive run of y.         (3)

Indeed the j-th particle of D y is at the position of particle j
after j-1 inverse sweeps I of y. If the run has length r, then
the first r-1 inverse sweeps all increase the head by one, so
particle r qualifies. To see the growth, a positive run of length
l>=2 retains its first l-1 positive sites and the head grows by
one. If the run was followed by zero, the last positive site
itself becomes zero, by the inverse flux rule. In that case
sweep r begins with a zero after the head and takes the head to
one. Hence particle r+1 fails. The full-width case is already
settled by particle r.

Let m=|y| and v=E y for the [erasure reflection](reverse-erasure.md).
Then D y=A^m v, and v has reverse erasure cost T-m. Reversing the
reverse erasure constructs v from empty by m singleton appends
and T-m ordinary sweeps. Follow this construction by m ordinary
sweeps, ending at D y. The entire computation takes T sweeps.

At any point just after the j-th append with j<k, take the
current word x_j, with s_j sweeps already spent. During the
remaining construction, track its eroder as a balanced prefix.
An append leaves that prefix unchanged and each sweep advances
it by G, by [prefix coupling](erasure-front-counterexample.md).
At the end its width is at most j, whereas every nonempty
balanced prefix of D y has width at least k by (3). Thus

    H(x_j) <= T-s_j.                                         (4)

## 2. Bounding a block of appends

For an erodible word x of width j ending in b consecutive
singleton factors, let H(x)-j<=u with u>=1. Then

    b+1 <= F(u)-u.                                          (5)

Here are the three pressure estimates used for this.

* If b>=8 the final eight singletons output at least two zero
  bits in their first eight ticks on any drive. This is a
  direct check of 256 inputs to the [driven queue](queue-cycles.md).
* If b>=512 the first 32 ticks have at least 17 zero bits.
  At depth 32 the singleton queue has one cycle with length
  16, and the largest number of ones on its words is 15.
  These numbers are obtained by lifting from depth zero.
  Projecting onto shorter depths cannot increase the period.
  Hence the transient bound for every drive is at most
  32 times 16 by the queue cycle theorem.
* If b>=K use the [arbitrary-drive estimate](clock-lift-pressure.md).
  The number of zero bits is at least 141506 and strictly greater
  than (35/4) log_2(b-K+1).

The inspected horizons never exceed j, hence all zeroes count
toward H(x)-j. The first estimate suffices for u=1, the second
for 2<=u<=16. The last forces b<K when u<141506, and gives
b<K+2^u otherwise. These imply (5).

## 3. Reading the blocks from right to left

Assume k>=2 since (2) is immediate at k=1. Group the first k-1
appends into r maximal consecutive blocks of lengths b_i.
Write j_0=0 and j_i=sum_(l<=i) b_l. The i-th block ends
after at least i-1 sweeps. Define

    u_i = T - j_i - (i-1),     0<=i<=r.

In particular u_0=T+1 and u_r=d+2-r>=1, since at most T-m
sweeps separate the r blocks. At the end of block i, the word
x_(j_i) ends with b_i singletons, and (4) gives
H(x_(j_i))-j_i<=u_i. Thus by (5)

    u_(i-1) = u_i+b_i+1 <= F(u_i).

Since F is increasing with F(u)>=u+1,

    T+1 <= F^r(d+2-r) <= F^(d+1)(1).

This proves (2). For (1) use F(u)+24<=2^(u+24) for all u>=1.
Iterating gives log*(k+25)<=log*(T+25)<=d+1+log*(25)=d+5.

The [integer routine](clock_lift_positive.py) applies (2) with
every power capped at the current test threshold. The first
successful d is a lower bound for T-k. The operations take
polynomial bit work in log(k+1), since F(u)>=2u and a power of
two can be capped by inspecting the bit length of the threshold.

Run `python -m unittest test_clock_lift_positive` for the short
pressure certificates, (3) and (4) through width nine, and the
integer inequalities at larger inputs.
