# Exact rank and jumps for the ternary counter

The triangular pass in the [exponential ordinary
family](frontier-counter.md) has a direct time coordinate. For any
row of n trits the [algorithm](ternary_jump.py) computes the unique
time in 0,...,3^n-1 from the all-zero row. It also recovers the row
at any binary time. Either direction costs O(n² log(n+2)) bit work
and O(n) bits after reducing the supplied time. This gives signed
powers from any starting row.

The construction uses prefix parities. It never forms any of the
long temporal words in the proof. It applies to the counter inside
these particular trajectories. There is no assumption that the
canonical orbit is a counter.

## Three copies of each time

Number trits starting at one. Take x_0(t)=0 as the left boundary.
The value x_j(t) is obtained from x_j(t-1) by adding one modulo
three if x_(j-1)(t)=0, and otherwise by reflection x -> 2-x.
All x_j(0) are zero.

Use a centered time interval of length L=3^j from -h to h,
h=(L-1)/2. The following formula gives trit j over that interval.
Take a binary word a of length L such that, at centered time s,

    x_j(s) = 1               if a[s+h]=0,
             2*(s mod 2)     if a[s+h]=1.

At j=0 use a=(1). Write e=h mod 2 and let p be the inclusive
prefix XOR of a over indices congruent to e, meaning even centered
times. For the next trit use the word of length 3L

    p || 1^L || complement(p).                                 (1)

To verify this, take the three copies of the previous interval at
times s-L, s, s+L. At each s they give three different values.
The middle one is 2*(s mod 2), and the outer two give the other
oscillation phase and 1 in the order selected by p[s+h]. This
also shows that p ends with one at every level. The number of
zero trits in the new interval is L, odd, and at the base it is one.

In the middle copy the new trit simply alternates between 0 and 2.
Every control zero there occurs at an even time. The previous new
trit is then 2, and both update rules give 0. In an outer copy the
control zeros occur at odd times. The usual reflection preserves
the bit in (1), and adding one at an odd time toggles it, because
the previous value is 0 or 1. This gives exactly the prefix XOR.
At entry to the middle copy p has ended at one, so there is no
change of bit. The right copy starts its XOR from one. At the
cyclic wrap its complement has ended at zero, which is the left
copy's starting bit before the XOR. These checks cover all joins
and prove (1) by induction.

In particular, given centered time s for the first j trits, the
next trit selects uniquely among s-L, s and s+L. Conversely that
choice is the next balanced ternary digit of the supplied time.
This independently proves the full 3^n period and reduces both
rank directions to one prefix-parity query per level.

## Computing all prefix parities together

Work in binary polynomials with U=1+z. For the prefix of length x
of word a keep

    M(x) = sum_(0 <= i < x, i=e mod 2) a[i] U^floor(i/2).

The required parity at s is the constant coefficient of M(x)
for x=s+h+1. Keep just B=M(L) and m=M(x). At the next level the
new query length is x, L+x or 2L+x. Put

    A = m(0),    C = floor((L+e)/2),    R = floor((x+e)/2).

Here m(0) means evaluation at z=0. The updated polynomials are

    B' = (1 + U^L) U^e B / z,
    m' = (U^e m + U^R A) / z                         left,
         (U^e B + U^(C+floor((x+1-e)/2))) / z        middle,
         (U^e B + U^L (U^e m + U^R (1+A))) / z       right.      (2)

Indeed the new even-centered indices have local parity 1-e in
the outer copies. The contribution of a selected a[2v+e] to the
left prefix is the sum of U^q for v+e <= q < R, namely
(U^(v+e)+U^R)/z. This gives the first m' formula. The middle copy
uses local parity e, starts its exponents at C and contributes a
geometric sum. Adding the whole left copy cancels U^C/z from
that sum because B(0)=1. The right copy has exponent offset L
and complements the left bits, giving the last formula. Taking
x=L in that formula gives B'.

Both polynomials start at one. Truncate them modulo z^n at the
start and lose one coefficient per division. This leaves the exact
constant coefficient for the last trit. Pack coefficients into an
integer. Since U^(2^k)=1+z^(2^k), a multiplication by any stated
power of U needs at most O(log(n+2)) shifts and XORs after truncation.
Each operation acts on O(n) bits. Time centering and division by
three use O(n) bits as well.

Run `python3 -m unittest test_ternary_jump` for direct comparison
against all phases through nine trits and signed jumps through 4096
trits. For example, `jump(data, -1)` inverts one full pass and
`rank(unrank(n, t))` returns t modulo 3^n.
