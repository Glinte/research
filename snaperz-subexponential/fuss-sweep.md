# One position rule for ordinary and even counting

For k>=1, use weakly increasing positions w_0,...,w_(m-1) with
0<=w_j<=kj, the k-Dyck domain. Set w_m=km for the right boundary.
Define F_k by y_0=0 and the following scan in increasing j.

    d = w_j - w_(j-1)
    y_j = w_j               if d > k
          y_(j-1)           if d = k, or d < k and w_(j+1) = w_j
          w_j + 1           otherwise.                              (1)

**Counting theorem.** Choose k=1 at any width, or k=2 at any even
width, and put m=n/k. Start with m zeros. The first return time of
(1) multiplied by k is p_n. For n>=2, the parity of the number of
visits to w_(m-1)=k(m-1) in that lap is epsilon_n. Width one has
p=1, epsilon=0.

This unifies the ordinary and [tilted](tilted-columns.md) systems.
In particular the [single-particle extension rule](pulse-extension.md)
has an analogue for odd widths. We prove that rule and the equivalence
for all k below. Only k=1,2 have been identified with the Snaperz
counts. The [direct algorithm](fuss_sweep.py) still takes p_n/k steps.

## 1. Inverting the scan

Every output position is at most w_j+1. In the increment case it
is at most kj since d<k. In the copy case y_(j-1)<=w_j. For d>=1
this follows from the one-step bound. If d=0, work back to the
start of that run of equal inputs. Before j, each of those particles
stays or copies its predecessor, as required. This argument also
shows that incrementing when d=0 starts a strictly new output run.
Consequently the copy branch occurs exactly on output ties.

Let a<c be successive starts of constant output runs, allowing
c=m at the end. Given w_a and w_c the intervening inputs are

    w_j = min(w_a + k(j-a), w_c),       a<j<c.                        (2)

Indeed copies permit gaps k, and after the first gap smaller than k
they require equality with the next input, through c. If c<m, its
gap exceeds k precisely when w_c>w_a+k(c-a). Otherwise it must be
less than k. Thus

    w_c = y_c - [y_c <= w_a+k(c-a)].

Start at w_0=0 and take w_m=km. This is a linear-time inverse on
the image and proves bijectivity on the finite domain.

## 2. Ordinary widths

At k=1 interpret w as ordinary particle positions. Apply the forward
occupancy gates in **decreasing** order. At a site with at least two
particles the last advances, and the others stay together. A single
particle instead takes in the processed site on its right. Hence
the first particle at distance one from the preceding occupied site
finishes together with that site's last particle. A preceding singleton
pulls them together and a preceding nonsingleton pushes its last
particle onto this site. A gap larger than one insulates this first
particle. These are precisely the cases of (1). The endpoint at site
m-1 has no further particle there to push.

Write B for this decreasing scan. The [triangular word identity](reflection-bridge.md)
S B = A S uses only disjoint commutations and S fixes the packed
root. Thus the periods agree. For m>=2 the last gate appears m-2
times in S and once per scan. In B^t followed by S, or equivalently
S followed by A^t, the sequence of values just after each last gate
is identical. Other gates do not touch the final site. The terminal
words on the root cycles thus agree up to a shift of m-2, which
suffices for the parity test.

## 3. Adding a pulse

Use strict positions x_0=0<...<x_(m-1) with x_j<=(k+1)j, and
write p(x) for the last one. Define a permutation B_k on each size
recursively. On size one it is the identity. With B=B_k put

    L(x) = p(B^(-1)x)+k+1,
    D(u,s) = (u,max(s,L(u))),          D((0)) = (0).

For p(x)<r<=(k+1)m the rule is

    B(x,r) = (B x,r+1)              if r < L(x)
             (B D(x),p(x)+1)        if r = L(x)
             (B x,r)                if r > L(x).                     (3)

Here (x,r) means appending r. At k=2 this is exactly the tilted
column permutation by (1) and (2) of [the extension lemma](pulse-extension.md).

To justify recursion, assume bijectivity and p(Bx)<=p(x)+1 on
size m. Then p(x)+k<=L(x)<=(k+1)m. The nonspecial cases of (3)
fill precisely the children of Bx with last position >=p(x)+2.
The slots still needed over By are therefore the children
(By,a+1) with p(By)<=a<=p(y). They correspond bijectively to
the x with D(x)=y, via a=p(x).

Indeed for y=(u,s), when s<L(u) there are no slots or such x.
When s>L(u) there is one of each. When s=L(u), p(By)=p(u)+1,
and all x=(u,a) with p(u)<a<=s give the slots once each. The
one-particle case has one slot as well. This proves bijectivity at
the next size, with the same bound on advances by (3). A special
step can leave the last particle stationary at k=1.

## 4. Changing the times sampled

Along a B orbit let p_j(s) be the position at index j and time s.
For 1<=j<m let c_j(s) compare p_j(s) with L of its strict prefix,
and let b_m=0. Descending in j set

    b_j = [c_j is equal] OR ([c_j is less] AND b_(j+1)).

Then

    p_j(s+1) = p_(j-1)(s)+1                     if b_j
               p_j(s)+[c_j is less]             otherwise.          (4)

Indeed the call on the prefix through j is B D when b_(j+1)
holds and B otherwise. Applying D only changes a less comparison
into an equality. This proves (4) inductively down the indices.
The first branch holds precisely on equality with p_(j-1)(s)+1,
since a greater comparison puts p_j(s) at least two sites farther
than p_(j-1)(s).

The comparison c_j(s) is unchanged if its threshold is replaced
by **p_(j-1)(s-1)+k+1**. The previous prefix before j was either
passed to B as is, giving exactly this threshold, or first passed
through D because b_j(s-1) held. In the latter case the actual
threshold can only be larger, and the current position is just
p_(j-1)(s-1)+1, strictly below both.

Now form

    w_j(t) = p_j(t+j)-j.                                             (5)

These are weakly increasing by (4) and at most kj. At s=t+j the
comparison in (4) is that of w_j(t)-w_(j-1)(t) with k. Also
b_(j+1)(s) holds exactly on w_(j+1)(t)=w_j(t). Substitution gives
(1). Since the future of w determines all the p_j from time m-1
onward, (5) is injective. The sets are equinumerous by just adding
j, so this is a conjugacy. The inverse samples w_j(t-j)+j.

For t=0,...,m-1 starting with w all zero, the first m-t entries
remain zero by (1). Hence at t=m-1 the inverse sampling gives
the packed pulse root (0,1,...,m-1). The final pulse is at its
maximum precisely on the stated terminal test, up to a fixed time
shift. This proves the k=2 claim by the tilted column count and
identifies the packed orbit for every k.

Run `python -m unittest test_fuss_sweep`. Tests include the
opposite gate scan through width ten, conjugacy to independently
marked columns through seven particles, inverse checks for five
values of k, and scalar canonical counts through width 40.
