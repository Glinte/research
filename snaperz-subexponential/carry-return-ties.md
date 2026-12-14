# Counting with individual gaps and a parity of ties

Number particles from zero. At frame t let P_j and P'_j be the positions
of particle j before and after the [particle sweep](facilitated-sweep.md).
The first particle always stays at position zero. Use the p sweeps
beginning at the packed root and ending back there. The histories are

    A_i(t) = P'_(i+1) − P'_i,       0≤i≤n−2,
    R_i(t) = [P_(i+1) = P'_i] xor [P_(i+2) = P_(i+1)],    0≤i≤n−3.

A is a single gap. R tells whether exactly one of the gaps at a gate
is zero. Measure each of these words separately. Let Z be the largest
number of distinct length-k factors divided by k over these words and
k≥1. Use ordinary factors without wrapping and bound Z below by one.

**Theorem.** [Ties().packed(n)](carry_return_ties.py) counts p, the
midpoint bit and the physical period in deterministic poly(n,Z) bit
work. No asymptotic estimate of Z follows. This is a different
criterion from the [movement histories](carry-return-stills.md). In
particular it asks for no joint word of a particle's movement and the
gap to its right, which would expose the [wall bit](carry-return-wall-bit.md).
It also requires no joint word of the two neighboring gaps.

## Two short sums per gate

Use the intermediate history C_i(t)=P_(i+1)−P'_i. It is also a single
gap history up to a change in order. Indeed
[packed reversal](family-reversal.md) gives

    P_j(t) = P_j(n−1−j−t)                    modulo p,
    C_i(t) = A_i(n−3−i−t)                    modulo p.

The second line follows by applying the first line at t for j=i+1
and at t+1 for j=i. Its substring ratio is at most Z+1 since a
rotation adds at most k−1 factors of length k. We therefore also use
separate C words, except C_0 which is the preceding A_0.

Consider one gate i<n−2. Write c=C_i(t), b=A_(i+1)(t−1) for the
two inputs and a=A_i(t), e=C_(i+1)(t) for its outputs. Check

    2a = 2c − 2[c=1] + [c=0] − [b=0] + R_i(t),
    a + e = c + b.

The first equality modulo two forces the displayed tie parity since
R_i is binary. If c=1 then a=0. If c≥2 then a=c. For c=0 we get a=1
when b is positive and zero otherwise. The second equality then gives
the correct right output in all cases. At the final gate i=n−2, the
right gap to the omitted sentinel is always positive. Simply toggle
c between zero and one and fix larger values to obtain a.

Apply the [separate sum verifier](carry-return-linear.md) to each
equality. Only four histories enter any one sum, with each expression
in c a single letter map. For a proposed interval first compare its
first frame against one literal sweep. For every other tick take the
preceding A as the input. The first equation failure is exactly the
first wrong frame by induction over ticks and then over gates within
a tick. R offers come from binary histories, as required.

The shared [discovery and horizon algorithm](carry-return-patterns.md#discovery-and-termination)
works unchanged for the integer gap histories, since unobserved values
are still zeros and copying works over arbitrary finite alphabets.
Intersect half-prefix match progressions for all stored A histories.
These are the output gaps, determining the entire successor row, so
invertibility gives the correct packed return. For even p, the sum of
these gaps at index p/2−1 is the last position at the midpoint. Test
whether it equals n−1. Use the direct answer at n=1.

## Measurements

    g++ -std=c++17 -O3 carry_return_pattern_measure.cpp -o /tmp/patterns
    for n in 31 35 50 69; do /tmp/patterns --ties "$n"; done

The fields are n, p and triples (d,k,i) for A and R separately. The
optional third argument after the executable is the period cap.

| n | A maximum | i | R maximum | i |
|---|---|---|---|---|
| 31 | 31110/18 | 25 | 32637/20 | 23 |
| 35 | 61728/19 | 26 | 63962/21 | 25 |
| 50 | 152801/28 | 33 | 150222/28 | 31 |
| 69 | 297057/29 | 33 | 296438/29 | 31 |

The ratio remains large at these widths even for the ordinary gap
alone. The [counter tests](test_carry_return_ties.py) compare with all
Catalan rows through width eight, check reversal, and test the first
error on perturbed and long compressed histories. The [scanner tests](test_carry_return_pattern_measure.py)
compare the maxima against literal sets of factors.
