# Positive entropy of the last particle's motion

Let d(h) count the [length-h motion words](peak-gap-moments.md)
of the last particle on Catalan rows of arbitrary width. These are
the h successive **increments** of the last occupied index b under
ordinary sweeps A. The [stopped basin](peak-gap-stopped.md) gives
the same language.

**Theorem.** Even on basin rows of any one width n >= h, at least
Omega(r^h) such words occur, where 1.406111 < r < 1.406112 solves

    sum_(e=0..4) r^(-4-e) / (1 - r^(-3q_e)) = 1,
    q = (1,1,2,5,2).

Thus the topological entropy of the closure of the union of those
motion sequences is at least log r. The limit of log d(h)/h exists
by submultiplicativity. Each fixed width alone gives entropy zero.
This result concerns the language, independently of the weights of
its words under any probability law.

## Reading the section letters

Use the [section coordinates](frontier-rotation.md) with triangle K,
inverse sweep I and injection J(x)=A(x+e_0). At a section time t
take a code w consisting of i >= 2 positive letters, then a zero,
then a residual code v. The row is

    (1, w_0+1, I K(w[1:])).

Write a=w_0. At each decoding decision K(v) is a root R_e of mass
0 <= e <= 4 padded by zeros, with R_0 zero. Allow a in 1,...,6.
The [timing identity](local-history-seams.md#2-timing-the-last-occupied-site)
gives the physical suffix from site i at times t+i+s as

    Y_s = J^s(0,0,I R_e)       for 0 <= s <= a,
    A Y_a                      for s = a+1.

The next section is at t+a+2. Its first zero stays at index i, so
the motion splits into consecutive blocks of a+2 increments starting
at t+i. In particular

    Y_1 = (1,0,R_e),
    Y_s = (1,e+1,1^(s-2),0,...)      for 2 <= s <= a.

If a>=2 the second increment is +1 for e=0 and -1 otherwise.
If a=1 it is 0 for e<=1 and +1 otherwise, by applying A to Y_1.
This distinguishes a=1 with e known. For a>=2, starting with the
third increment, count consecutive +1's. There are exactly a-2,
because A Y_a starts with (e+2,0) followed by the sweep of the
padded all-one word of length a-2. Its support cannot extend.

For a>=2 the section return pops a, appends e+2 to the positive
letters, and sets K(v) to A^3 of that padded all-one word. This is
R_(a-2) by the gate rule for lengths zero through four. For a=1
the return appends one and advances K(v) by A^3. This latter rule
also holds for general K(v). Since A^(3q_e) fixes R_e (the five
periods are 1,1,2,5,6), allow ones in groups of q_e and skip the
whole group upon reading its first one. This restores the residual
at each decision.

## Messages of a common width

Start with e=0. Form messages beginning with two sixes, followed by
any concatenation of blocks

    (2+e) 1^(j q_e),      0 <= e <= 4,   j >= 0.

Their costs h add a+2 per letter. With m letters, append 2m-2+n-h
unread ones, giving i positive letters in total. Add a zero and a
zero residual of length h-3m >= 10. The code has length n-1 and
mass n-2. Its prefix deficits are at most one since it starts with
positive letters and ends in zeros. Decoding gives a Catalan row
by [prefix preservation](frontier-balanced.md). Only the first m
pops matter, so every popped letter belongs to the message.

Start observing at time i. Then Y_0 is zero and Y_1 has last site i,
so b=i-1 at the start by unit speed. Every site through i-1 is
active somewhere. The first two are initially occupied, and for
2 <= u < i the timing identity at site u gives a positive first
injection at time u+1. Thus this phase belongs to the basin.

The cost generating function is z^16/(1-W(z)) with
W(z)=sum_e z^(4+e)/(1-z^(3q_e)). The smallest positive pole is
1/r, simple and alone on its circle by the terms of degrees four
and five. Hence the number of messages is asymptotic to a positive
constant times r^h. The increment decoder separates them.

Even restricting to letters 1,2,3 and beginning with two threes
gives Omega(s^h) words for s^3=s+1, s>1. Here W uses e=0,1 only
and four residual sites suffice. The positions of the nonunit
letters rotate among i slots, and their values together with e+2
rotate once per nonunit pop. Hence these examples have periods
O(n²). The [fixed interior zero](peak-gap-scanner.md) excludes
erodibility in both constructions. No lower bound on the complexity
of a single packed trajectory follows.

## A sufficient condition for the erodible language

Suppose every Catalan word y admits a Catalan prefix u (possibly
empty) such that u || y ever hits its final site. Then the erodible
and full motion languages coincide. Indeed take a realization of
an h-step word of width at least h+1 as above or by prepending copies
of a silent Catalan block, and let y be its final row. The last h+1
particles in u || y are the same up to translation. Each inverse
update needs only the previous rank and the ranks to its right, so
the [inverse cone](peak-gap-reflect.md) preserves these h increments.
Remove the [longest shielded prefix](terminal-observation.md) from
u || y. The remaining suffix is erodible and nonempty by the hit
hypothesis. The removed prefix evolves independently, so removal
translates the entire last-particle history.

The hypothesis remains open. Through width seven every y even
occurs as the exact suffix of an erodible row of width at most
eleven. A complete test of these finite cases uses the fact that
a Catalan word is erodible exactly when its ordinary cycle has no
permanently empty site, by the shield characterization.

Run `python -m unittest test_terminal_motion_entropy` for direct
physical decoding, the residual identities, a rational bracket
for r and the finite suffix test.
