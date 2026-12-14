# A single interval needs a long chain of charged sites

Take L consecutive rows in inverse time on the packed lap with
no repeated phase. Call a receiving site charged if a birth
inside these transitions has pile h different from the number b
of left collisions in its episode. Count sites, regardless of
the number of charges at a site. The
[seven-cut result](rank-clock-quiet.md) requires linearly many
charged sites in every exponentially long interval.

In fact **one contiguous spatial interval of linear width**
must have a charge in every seven successive sites. Moreover
inside that interval a strip of piles has almost no repetitions
throughout the original time interval. The result uses one
window at a time. Individual charged sites can change between
windows.

## Observation cuts

Index sites from zero. Write \(P_i=\sum_{v<i}x_v\) for the
mass before i, \(S_i=[x_i>0]\), and \(F_i=P_i-P_i'\) for the
flux, with a prime denoting one inverse tick. Include the
exteriors \(P_0=0,P_n=n,S_0=1,S_n=0\).

Suppose \(L\ge12(n+2)\). Trim \(4(n+2)\) rows on either side
to leave a core of \(T=L-8(n+2)\) rows. Use cuts 0 and n,
and every cut \(7\le i<n\) for which \(i-6,\ldots,i\) have
no charge in the original window. The seven-cut theorem
gives \(P_i\) a period \(q_i\le n+2\) on the core.
The same period works for \(S_i\) since
\(S_i=[m_i>P_i]\) with constant adjusted mass \(m_i\).
Use \(q_0=q_n=1\).

**Theorem.** For some consecutive observation cuts \(l<r\),
the following data distinguish all T times t on the core,
using \(Q=\operatorname{lcm}(q_l,q_r)\).
\[
                     \left(t\bmod Q,\ x_{[l,r)}(t)\right).       \tag{1}
\]
In particular each fixed strip row occurs at most
\(Q\le(n+2)^2\) times. Put \(d=r-l\) and let M be the
maximum strip mass on the core. Then
\[
           T\le Q{M+d-1\choose d-1}
             \le(n+2)^2{n+d-1\choose d-1}.                      \tag{2}
\]
At each fixed residue the strip mass \(P_r-P_l\) is fixed,
giving the first binomial. Every seven consecutive sites
strictly between l and r contain a charged site by the cut
selection.

### Why independent repetitions suffice

Suppose instead **every** strip has a repeated key (1).
The two occurrences need not be at the same times for
different strips.

Extend each boundary word \((P_i,S_i)\) periodically in both
directions, using the given period. Derive \(F_i\) by
differencing. For fixed boundary fluxes the strip update is
a partial injection. Subtract \(F_r\) at the last pile,
apply the inverse sweep to the strip alone and add \(F_l\)
at the first pile. This is the order of the gates on the
full row. It works also for a single site.

On each strip repeat the path from the earlier occurrence
of (1) up to but excluding the later one. Its length is a
multiple of both boundary periods. It obeys every strip
transition for the extended fluxes. It agrees with the
original strip throughout the core by determinism forward
and injectivity backward.

The leftmost support of this repeated strip agrees with the
prescribed \(S_l\) for all time. Likewise at its right end
\[
            x_{r-1}(1-S_r)-[x_{r-1}>0]=F_r .
\]
Both tests hold on the repeated path, hence everywhere.
Consequently **every join works at every time**, even with
different periods on the two participating strips. The
assembled trajectory follows the exact inverse sweep.
It agrees with the packed orbit at a core time, so it
coincides with that orbit forever.

Now look only at the strip containing site zero. Its
repetition length is less than T. The head therefore has
that same period, yet its value n occurs just once per
packed lap. This contradicts \(T\le L\le p\), where p is
the first packed return time. This proves (1).

## Time and width

For any positive integer b, if
\[
     L\ge12(n+2),\qquad
     L>8(n+2)+(n+2)^2{n+b-1\choose b-1},
\]
one needs at least b consecutive interior sites with
no run of seven uncharged sites. In particular:

* If \(L\ge2^{\epsilon n}\) one can take
  \(b=\lfloor c_\epsilon n\rfloor\), since the logarithm
  of the binomial is \(O(b\log(2n/b))\).
* For \(b=\lceil\log_2 n\rceil\) it suffices to take
  \(L=\exp(O(\log^2 n))\). Each such window requires a
  logarithmic number of charged sites within one interval
  of logarithmic width.
* For every fixed b the displayed threshold is polynomial.
  A sharper local test uses the actual strip masses and
  boundary periods in (2).

The proof says more than a bound on the joint period of
many independent strips. Even if their least common multiple
would be exponential, the packed head rules out their local
repetitions occurring together. The condition places no upper
bound on how long a genuinely active strip can keep producing
new rows.
