# Ordinary mask readings at arbitrary simultaneous time shifts

The [two pulse periods](rank-mask-lag-open.md) separate ordinary
from reflected scores at zero shift. A large ordinary time shift
could bring those periods together. Here is a stronger separation
that permits **any polynomial number of arbitrary shifts at once**.

On the same open strip there are distinct native Catalan rows of
width n, with the update, conservation and reflection properties
there, such that

* any w ordinary masks read with individual shifts have joint
  cyclic factor score at most \((Cw)^{C\sqrt n}\) for an absolute
  constant C, even allowing repeated edges.
* The same bound holds on the zero clock for w shifted diagonal
  minima from any of the interior cuts and radii below.
* At all those cuts and radii the reflected scores
  \(R_b(j), E(M_j(t),M_j(-t))\) and the current score \(E(F_j)\)
  are each \(2^{\Omega(n)}\). Even the
  [reflection center test](rank-mask-lag-centers.md) has
  exponentially many centers sharing one pair of exponentially
  long preceding words.

One can even prescribe **any** \(w(n)=2^{o(n)}\) and choose
the construction to give joint score
\(2^{O(\sqrt{n\log(2w)})}=2^{o(n)}\) at that many arbitrary
shifts, while retaining the same exponential lower bounds.

Thus a bootstrap from ordinary readings to the diagonal test using
arbitrary ordinary time translations still needs additional input
on this strip. This is an open example with free exterior updates.
The adjacent ordinary scores are small here. It leaves the packed
implication from average ordinary scores to adjacent scores open.

## One stream

Fix \(t\ge 8\), and set
\[
 d=2^t,\quad p=d^t,\quad B=4d^3,\quad N=B^t,\quad
 L=8p,\quad K=8LN,\quad r=t^2+t,\quad n=40r.
\]
For \(0\le i<d\) put \(D_i=2d^2 i+i^2\). These digits are
strictly below \(B/2\), and each sum \(D_i+D_j\) determines the
unordered pair. Integer division by \(2d^2\) gives the sum of
indices and the remainder gives the sum of squares. Hence each
nonzero difference determines the ordered pair as well.

For \(s=\sum_{i<t}s_i d^i\) in \([0,p)\) put
\[
 V(s)=\sum_{i<t}D_{s_i} B^i,\qquad
 A_s=L(N+V(s)),\qquad C_s=-A_s+s.
\]
Use a binary stream X of period K with ones precisely at
\(A_s,C_s\) modulo K. The pulses are separated by more than
\(7p\), since distinct values of V differ by at least one, and
the two families lie in disjoint arcs with gaps larger than L.

## The translation bound

For any w shifts \(h_j\), we claim
\[
       E\big((X(a+h_j))_{j=1}^w\big)
           \le O(wB)(Cw)^t .                                    \tag{1}
\]
Take a length m. If \(4m>LN\), the period bound \(K<32m\)
suffices. Otherwise choose the least \(0\le u\le t\) such that
\(G=LB^u\ge4m\). Group pulses of one family by the upper digits
\(a=\lfloor s/d^u\rfloor\). For each sign \(\sigma=\pm1\), the
anchor of that group is
\[
 T_\sigma(a)=\sigma (LN+G V(a))+[\sigma=-1]d^u a.
\]
The offsets within a group are fixed. They are \(L V(e)\) for
the plus sign and \(-L V(e)+e\) for the minus sign, for
\(0\le e<d^u\). These lie in \([0,G/2)\) and \((-G/2,0]\),
respectively, since \(V(e)\ge e\). Here and below shorter digit
strings are padded with leading zeros.

Unless all windows are empty of pulses, choose one window that
hits a group, and record its sign and the location of that
anchor relative to the window. This costs \(O(wBm)\) choices.
Indeed the offset has magnitude at most \(G/2+m\), and
\(G<4Bm\) if \(u>0\). For \(u=0\) the offset is inside the
window because the group is a singleton. Denote the reference
anchor by \(T_\sigma(a)\), leaving its high digits unspecified.

For each window, including the reference window itself, try
either sign \(\tau\) of a group it might hit. A possible anchor
difference is
\[
  T_\tau(b)-T_\sigma(a)
   =(\tau-\sigma)LN+G(\tau V(b)-\sigma V(a))
    +d^u\big([\tau=-1]b-[\sigma=-1]a\big).
\]
Modulo K it must be within \(2G\) of the prescribed difference
of shifts. The final correction has magnitude below \(p\le G/8\).
Thus there are only **constantly many** candidate integers
\(\tau V(b)-\sigma V(a)\). Indeed their absolute values are
less than \(N/B^u\) and \(K/G=8N/B^u\).

For each candidate the digit sums or differences are unique if
they exist. Sums are below B and differences have magnitude
strictly below \(B/2\), giving uniqueness one digit at a time
modulo B. For each of the \(t-u\) high digits of a, list the values
requested by these tests over all windows and candidates.

* For equal signs, a nonzero digit difference requires a single
  value of that digit of a. A zero difference requires nothing
  and contributes zero to \(b-a\).
* For opposite signs, each digit sum permits at most two values
  of that digit of a. Either determines the corresponding digit
  of b.

Record which listed value that digit equals, or that it equals
none. This costs at most \((Cw)^{t-u}\) choices. The record
decides feasibility of **every** candidate and its exact correction
in the anchor difference. Hence every intersecting group can be
placed relative to the recorded anchor, and its fixed offsets give
all the words. This proves (1).

## Application to the strip

Use the [same strip equations and zero clock](rank-mask-lag-open.md#identifying-the-zero-clock)
with this X. The full period \(10K=640\cdot 2^{4t^2+2t}\)
fits the [distinct completion](rank-mask-open.md#optional-distinct-exterior-rows)
since \(10K<4^{2r+6}\). As before take \(2r\le j\le6r\)
and \(0\le b\le r\).

For any fixed starting residue modulo ten, each shifted mask
word of length m needs a shifted X word of length at most
\(\lceil m/10\rceil+2\), since its two supports see holes
on consecutive sites. The completion uses only parity for the
other supports. For the diagonal minima the same argument uses
residue modulo four and length \(\lceil m/4\rceil+2\). Thus (1)
gives the claimed simultaneous upper bounds.

Consider any \(|c|<8r\). For \(0\le s<p,\ 2p\le l<3p\) take
\(a=A_s-l\). The readings
\[
                 X_{a+e},\qquad X_{c-a-e},\qquad 0\le e<4p
\]
have one pulse each, at \(e=l\) and \(e=l+c-s\), respectively.
They recover both indices, giving \(p^2\) distinct factors.
By the [pulse decoding formulas](rank-mask-lag-open.md#recovering-both-pulse-phases)
the mask pair and the current each recover such readings in
\(40p\) ticks, and the diagonal pair in \(16p\) zero indices.
This proves the three exponential lower bounds.

## Choosing the digits for a prescribed number of shifts

Let \(n=40r\) grow with \(w=w(n)\ge1\) and
\(a=\log_2(2w)=o(r)\). Instead of fixing the digit count t
and alphabet size d together, set
\[
        t=\lfloor\sqrt{r/a}\rfloor,\quad
        h=\lfloor r/t\rfloor-1,\quad d=2^h .
\]
Keep all other definitions in terms of these parameters.
For large r both t and h exceed eight and
\[
          r-2t< ht\le r-t .
\]
Thus \(p=2^{ht}=2^{r-o(r)}\) and
\(10K=640\cdot 2^{4ht+2t}<4^{2r+6}\).
The same proof of (1) costs
\(O(h+ta)=O(\sqrt{ra})\) bits in the log of the score.
All lower bounds still apply since they use only the spacing
and placement of the pulses and \(r=o(p)\).

## Many centers with the very same history

Write \(z=2-8r+j\) and \(w(a)=4a+2-z\). At \(w(a)\) the
diagonal reads \(2+2X_a\). The next three entries are
\(0,4-2X_a,0\). Use any binary encoding distinguishing 2
and 4, including those [probes](rank-mask-lag-probes.md)
that still distinguish them after deleting the common amount.

For each \(p/4\le c<p/2\), use center \(h=4c+4-2z\), so
\(h-w(a)=w(c-a)\). Choose \(u,v\) independently in
\(\{0,p/8\}\). Set \(s=c+u+v\) and \(a=A_s-u\).
Then \(c-a=C_s-v\). Each endpoint is either a pulse or
strictly before one, independently. Both preceding p-letter
X words are entirely zero by the spacing bound. Thus the same
two preceding words of length \(4p\) give all four choices at
every indicated center. At dyadic scale \(8p\) all these centers
fit, giving \(A_{8p}(h)\ge(4p+1)^2\) and normalized center
score at least \(p/16\).

## Physical lags with identical initial strip data

Take **any** \(4\le i,j\le8r\). Apply the
[lag test](rank-mask-lags.md) to \(M_i(t),M_j(-t)\), even
requiring agreement in all strip piles, currents and prefix
masses throughout the first p ticks and also the p preceding
ticks in **both** time directions. A single common history gives
exponentially many lags, each with exponentially long agreement.
In fact the same starts work simultaneously for all these cuts.

Again take \(p/4\le c<p/2\) and \(u,v\) independently in
\(\{0,p/8\}\). This time put
\[
        s=c+u-v,\qquad a=A_s-u,\qquad T=10(a-p).
\]
Then \(c-a=C_s+v\). Read the two masks from T. Their respective
first variable letters occur at offsets
\[
            10p+5-i,\qquad 10(p-c)+j-8.
\]
Indeed, in frame x the only mask letters affected by \(X_x\)
have local time (tick plus cut index) from \(10x+5\) through
\(10x+8\). The first two equal \(X_x\) and the last two equal
\(1-X_x\). Thus the first offset above reads \(X_a\).
In decreasing time the first variable letter has local time
\(10(c-a)+8\), so the second offset reads \(1-X_{c-a}\).
No earlier frames in these readings
have pulses. This gives all four pairs with common preceding
words, at \(p/4\) different positive lags \(10c+13-i-j\).

To see the common initial strip data, at \(\pm T+e,\ |e|\le p\),
the [strip equations](rank-mask-open.md#two-readings-of-one-stream)
use stream letters within \(p/10+16r\) of either \(a-p\)
or \(-a+p\). Indeed the hole index differs from
\(\pm 2(a-p)\) by at most \(2(p+8r)/10+3\), and its mate
is obtained by negating and adding \(\theta+j\).
The terms linear in a cancel in the prefix masses. The two
frame centers have distances \(p+u\) and \(p-c+v\) from
their respective pulses, both at least \(p/2\) and at most
\(2p\). By the spacing bound all these letters are zero.
This proves the claim including the common initial data.

Run [the sparse checker](rank-mask-lag-shifts.py) with
`python rank-mask-lag-shifts.py`. It takes the smaller \(t=3\)
case, checks all digit groups, all pairs of upper digit strings
and their difference and sum multiplicity bounds, and verifies
the four physical choices for two lags including sample rows of
the common initial history.
