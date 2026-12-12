# Contracting a whole chain of stopped-marker steps

Use the [two threshold returns](peak-gap-terminal.md) \(R_{j,s,h}\)
and their common reversing involution \(E_{j,s}\). At each \((j,s)\)
the input set \(V_{j,s}\) consists of admissible prefixes of length
\(j\) with excess \(\delta(u)=\sum u_i-j\le s\).
Products of maps act from the right. A weighted product adds elapsed
times at the successive arguments.

For \(v\in V_{j,s}\), start at
\(L_s(v)=(v,1+s-\delta(v))\). Apply the
[marker step](peak-gap-code.md) \(H\) up to and including the
first step deleting a site. Denote the resulting prefix by \(M_s(v)\)
and the number of steps by \(m_s(v)\). The walk can take many steps
even for \(s=0\).

**Contraction theorem.** Write \(P(u)=R_{j,d,1} E_{j,d}u\)
where \(d=\delta(u)\), with the weight of the indicated return.
This is a weighted involution on each set of exact excess \(d\).
Then, with \(u=E_{j,s}v\),
\[
       M_s(v)=P(u),\qquad m_s(v)=s-\delta(u)+\operatorname{weight}_P(u).
\]
In particular \(M_s E_{j,s}\) is independent of \(s\) on its common
domain, and increasing \(s\) adds just one to its clock. A chain
endpoint and weight need at most one threshold-two query on **width
\(j-1\)** plus quadratic coordinate work in \(j+s+1\). This statement
does not bound the cost of the smaller query.

There is an alternative weighted factorization,
\[
 M_s=R_{j,0,1}\, R_{j,1,1}\cdots R_{j,s,1},
\]
with each factor acting as the zero-cost identity outside its domain.
The reversal \(E_{j,s}\) therefore reverses \(M_s\) with the same
weights. In particular at \(s=0\) the chain is precisely the lower
threshold-one return.

## One unit of excess

At the first sweep of \(L_s(v)\), suppose the isolated sweep of
\(v\) ends in zero or at least two. Let \(v'=H(v)\). The threshold-one
return is immediate to \(v'\). The terminal pile *before* the marker
decrement has size \(1+s-\delta(v')\). When \(\delta(v')=s\) the
marker drops right then. Otherwise we continue from
\(L_{s-1}(v')\). The same description at \(j=0\) just decreases the
single pile until its last unit drops.

If the isolated sweep ends in one, it pulls the entire appended
pile and leaves its terminal zero. The ordinary trajectory and
the marker trajectory now agree through the next creation of a
positive terminal. This first positive value is one, so the marker
drops. The new prefix is the threshold-one return, has exact
excess \(s\), and the durations agree. This proves
\(M_s=M_{s-1}R_{j,s,1}\) with the stated extension by the identity.
Take \(M_{-1}\) to be the identity for this argument.

## Where the threshold-one involution acts

Let \(K_r=D A^{r-1}\) denote the contact reflection in mass \(r\)
at the indicated physical width. Its rank
\(i\) reads that position after \(r-i\) sweeps. The map \(E_{j,s}\)
can be computed by applying \(K_{j+s+1}\) to \(L_s(u)\) padded with
\(s\) zeros and retaining its first \(j\) entries. Indeed padding
does not change those rank samples. By the
[rank rule](facilitated-sweep.md), the next position of rank \(i\)
depends only on old ranks through \(i+1\), so all the samples
only need particles through rank \(j+s+1\), without a subsequent
wall test. This also proves that the first \(r-1\) particles of
\(A K_r x\) have the positions of \(K_{r-1}\) on the first
\(r-1\) particles of \(x\). Use \(A K_r=K_r I\), or the particle
diagonal with rank \(i\) at time \(r-1-i\). Here \(I=A^{-1}\).
The last position of \(A K_r x\) is the last position of \(Ix\).

Set \(r=j+s+1\) and work on **width \(j+1\)** with \(x=L_s(u)\).
Padding preserves the reflection diagonal but need not preserve
the subsequent last-particle move. If \(\delta(u)<s\), the marked
pile has at least two units, so \(I x\) keeps the last position
\(j\). Indeed the inverse gate into a positive terminal removes
at most one. Hence \(A K_r x\) there keeps a positive
terminal, and its first \(r-1\) particles give
\[
             R_{j,s,1}E_{j,s}u=E_{j,s-1}u
\]
with cost one. If \(\delta(u)=s\) and \(u\) ends in zero, the terminal
one cannot be removed either. This time the first \(r-1\) particles
give the contact reflection of \(u\) padded by \(s\) zeros, truncated
back to width \(j\). Its last occupied site is unchanged.

The remaining case is \(u=L_s(w)\) for a shorter prefix \(w\).
The terminal one in \(x=(u,1)\) is pulled back in \(I x\), moving
the last particle to site \(j-1\). Thus \(A K_r x\) has an empty
terminal after a pull, with first \(r-1\) particles given by the
reflection of \(u\). Undoing this pull gives
\[
             E_{j,s}L_s(w)=I(E_{j-1,s}w\,\Vert\,1).
\]
The threshold recursion therefore gives
\[
 P(u)=L_s\big(R_{j-1,s,2} E_{j-1,s} w\big),
\]
with weight one plus the lower weight. These cases prove the promised
formula for \(P\), including preservation of exact excess. For empty
\(u\), \(P\) fixes it at cost one.

Finally on exact excess \(s\), \(M_s E_{j,s}\) is \(P\), since the
lower \(M_{s-1}\) is then inactive. On smaller excess it equals
\(M_{s-1}E_{j,s-1}\) with one extra tick. Induction proves the theorem.
The [implementation](terminal_recursion.py) includes the direct
walk, the product and the single-query rule. Run
`python3 -m unittest test_terminal_recursion` for their comparison,
including the reflection identities and symmetric durations at every
\(j+s\le7\).
