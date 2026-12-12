# Reading a physical site at any time on the ternary counter

The [counter](frontier-counter.md) has r trits, width linear in r
and ordinary period (r+1)3^r times a fixed integer. We can
[rank and unrank](ternary-jump.md) its trit row. This note extends
random access to **every physical cell, at every signed sweep time**.
It also counts the number of head-one observations in any interval.
The counter itself is silent at the terminal and belongs to a different
cycle from the packed root.

The [algorithm](ternary_site.py) uses a constant number of trit jumps,
O(r) additional trit work and a constant number of operations with
the fixed local tables. The bit bound for a cell is O(r² log(r+1))
after reducing the signed input time modulo the period. Ordinary
division suffices for this reduction. For visit counts keep the
quotient to add the corresponding whole laps.

## 1. Two clocks

Write D for the number of letters in each symbol W and B=643D+10
for the ordinary time to scan one symbol. Divide the query time by B
with nonnegative remainder. Divide the quotient by r+1 in the same
way, giving the number of complete passes and a remainder s.
Unrank the row u at this pass, with v its successor. At the symbol
boundary the controller and queue are

    s = 0       #          u
    s > 0       v[s-1]     u[s:] || # || v[:s-1].

This follows by emitting the previous controller symbol at each step.
The pass map is invertible, so the convention covers negative times.

Inspect the first queued symbol. Each of its eight positive letters x
costs 643+x and each zero costs 643. Power the small controller along
each complete or partial zero run as in the counter proof. After k
completed letters the queue of letters is the length rD substring
starting at k of the symbol encodings of the queue followed by that of
the **original controller**. Indeed the completed output is a prefix of
that encoding. No expansion of zero runs is needed.

Within the current letter scan the first head-one section has length
4+x, followed by 213 sections of length three. Denote the section
offset by l in 0..213 and the remainder within it by b. If the
original symbol quotient was q, the number

    214(qD+k) + l

jumps by one precisely on entering a head-one state. Subtraction gives
the count in any half-open interval (start, end].

## 2. A pointwise retiming

Let A be the sweep, I its inverse, J(y)=A(y+e_0). At a section
boundary T use the [triangle code](frontier-rotation.md) w with
a=w_0. Its first zero is at i=214(rD-1). The next boundary is at
T+a+2. Write X_t for the ordinary physical state. For 0<=b<=a+1,

    X_(T+b)[0]     = 1 if b=0, else a+3-b,
    X_(T+b+1)[1]   = 0 if b=0, else w_1+1.

For every 2<=h<=i the suffix X_(T+b+h)[h:] is

    J^b(0 || K w[h:])                  if b<=a,
    A J^a(0 || K w[h:])                if b=a+1.              (1)

Here K(c || y)=c || I K(y). Formula (1) keeps track of the exact
times in the [shortening argument](frontier-boxes.md#3-moving-the-terminal-observable-to-three-cells).

To prove the base h=2 put v=w[2:]. The suffix at site two starts at
I K(w[1:]) at T, then equals K(w[1:]) at T+1. From T+1 through
T+1+a the suffix starting at **site one** is
J^u(0 || K(w[1:])) for u=0..a.
After the first injection this last word is (w_1+1,0) followed by K v.
Further injections leave its positive head unchanged and inject on the
suffix. Dropping that head at times T+2 through T+1+a gives the first
a terms of (1). At the next boundary the new code is (w_1,R(a,v)).
The suffixes at site two at that boundary and one tick later are
I K R(a,v) and K R(a,v). Since K R(a,v)=A J^a(0 || K v), these
supply the last two terms of (1).

For h<i put w[h:]=(c,z), c>0. Drop the first cell of (1) after
shifting one tick. The terms b=1..a give injections 0..a-1 on
(0 || K z) by the same positive-head argument. The final A term,
after dropping its head, gives J^a(0 || K z). At the next boundary
positive passage gives w'[h:]=R(a,z). The b=0 term of (1) with
its first cell dropped is then K R(a,z)=A J^a(0 || K z). This
proves the induction.

Thus to query site j at time t use h=min(j,i) and the section at
time t-h. For 2<=j<i the answer is zero at b=0, w_j+1 for b=1..a
and w_j at b=a+1. If x_0,...,x_m is the current letter queue,
m=rD-1, the positive prefix at offset l reads 2+x_u when
j+l=214u and one otherwise. This includes the appended 2+x_m
after the active step.

## 3. The last few sites

Let Z be the controller shape before the current letter, padded
with zeros. At h=i the input to (1) is (0,0,I Y) where

    Y = K w[i+1:]
      = (x_m,I Z)                     if l=0,
        A^(3l) J^(x_0)(0 || Z)        otherwise.

These are the fixed-zero collision and positive passage rules.
The [support bound](frontier-counter.md#4-initial-state-balance-and-occupancy) for
these triangles is ten sites, and the words in (1) have support
inside the first twelve sites of that suffix. All calculations can
therefore be done on at most twelve sites. Later cells vanish.

Run `python -m unittest test_ternary_site test_ternary_jump`.
The site tests compare (1) to direct physical sweeps on short letter
queues with the full 213-step spacing, and check the local inverse
law at sparse times up to and beyond a 200-trit period.
