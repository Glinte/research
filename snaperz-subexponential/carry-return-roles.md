# Separate clocks for gap roles and consecutive zero pairs

This is an exact alternative to the [gap and tie clocks](carry-return-ties.md).
It keeps one binary history per role and one integer history per site. The
constant-depth version gives another sufficient condition for subexponential
counting. The estimates below are measurements, with no asymptotic upper
bound on these histories.

## The role of a gate

Use gap indices \(0\le i<n-1\). Before gate \(i\) in a left-to-right
sweep, let \(C_i\) be its left gap and \(B=A^-_{i+1}\) its right gap,
where \(A\) is the post-sweep gap row and the superscript \(-\) means
the preceding frame. At the final gate set \(B=2\) and discard the right
output. Write
\[
 f=[C_i=1]-[C_i=0,\ B>0],\qquad A_i=C_i-f,\qquad C_{i+1}=B+f.
\]
Use the classes
\[
 c=\min(C_i,2),\quad b=\min(B,3),\quad
 a=\min(A_i,2),\quad h=\min(C_{i+1},2).
\]
The two input classes determine both output classes. In particular
\(a=2\) exactly on \(c=2\), and \(a=1\) exactly on \(c=0,b>0\).
The remaining numerical history is \(Z_i=(A_i-2)_+=(C_i-2)_+\).
At every nonfinal gate it obeys
\[
 Z_{i+1}-Z^-_{i+1}=[c=1,b\ge2]-[c=0,b=3].                 \tag{1}
\]
Indeed an upward step has to start at two or higher to change the excess.
A downward step has to start at three or higher.

Call \((c,b)=(0,0)\) a \(J\). Fix a cap \(d\ge0\). The binary roles
have labels \((c,b,x,y)\), where the last two entries count consecutive
\(J\)'s up to the cap.

* When \(h=0\), \(x\) counts from gate \(i+1\) of this frame and proceeds
  to the right in the same frame. Otherwise \(x=0\).
* When \(b=0\), \(y\) counts from gate \(i+1\) of the previous frame and
  proceeds to the right one frame earlier at each gate. Otherwise \(y=0\).

The first gate has \(c<2\). The final gate has \(b=2\), so neither
count goes out of range. To initialize at the packed root, use \(Z=0\)
and all previous \(J\) bits zero. Reversing the gates from right to left
on the all-zero gap row gives \(c=1\) at every gate of the prior sweep.

## Linear verification with at most \(\max(10,4d+5)\) terms

Interpret each bracket as a sum of the indicated binary roles at that
gate. Let \(X\) be \(\min(d,1+x)\) on \(J\), zero elsewhere. Define
\(Y\) the same way using \(y\). Apply (1), the first-gate rules
\(Z_0=0,\ [c=1]_0=[a=1]^-_0\), and the final-gate rule that its roles
sum to one. At every nonfinal gate check
\[
\begin{aligned}
 [h=0,x=s]_i&=[c=0,X=s]_{i+1}     &&(0\le s\le d),\\
 [h=1]_i&=[c=1]_{i+1},\\
 [b=0,y=s]_i&=[a=0,Y=s]^-_{i+1}  &&(0\le s\le d),\\
 [b=1]_i&=[a=1]^-_{i+1},\\
 [b=2]_i&=[h=2]^-_i-[Z^-_{i+1}>0],\\
 [b=3]_i&=[Z^-_{i+1}>0].
\end{aligned}                                                    \tag{2}
\]
The penultimate line uses the old outgoing class here to recognize an
old stationary high gap next door. Summing \([a=2]^-\) there would include
a quadratic number of doubly labelled roles at \(c=2,b=0\).

Given a correct previous frame, the right sides prescribing \(b\) sum
to one and select the correct class. Nonnegative bit offers thus give one
role per gate. Read the gates from left to right. At zero the old output
determines \(c\). Thereafter the first two lines, summed over \(s\) in
the first line, force \(c=0,1\) or the remaining class \(2\). This
determines all unlabelled roles, and (1) determines every excess. The
old labels are forced by the third line. The first line now forces the
current labels by descending induction from the final gate. This proves
uniqueness. A literal first frame of an offered block followed by (1) and
(2) therefore detects the first incorrect frame exactly.

For the arity bound, either labelled left side contains at most
\(2(d+1)+1\) terms. For \(d>0\), the corresponding right side contains
at most \(d+3\) terms at zero, and at most \(2(d+1)\) terms at a positive
label. At \(d=0\) each has at most four. The largest unlabelled equation
with no free tags is the ten-term \(b=2\) test. The tests for a class of
one use at most \(2(d+3)\) terms.

## Counting and measurement

[Roles](carry_return_roles.py) is a circuit for the
[independent stride](carry-return-strides.md) and
[pooled nested](carry-return-pooled.md) learners. State keys store \(Z\)
and all roles with \(c\ne1\). These suffice to recover \(A=Z+a\) and
the old labels. Matching states give matching rows. Conversely every row
of this permutation has a unique past, so the state words have the same
least joint period as the rows. The midpoint test is
\(\sum_i A_i=n-1\). For any fixed cap, subexponential grammar sizes and
path stride products for each separate history suffice for deterministic
subexponential counting by the pooled learner. For ordinary grammars of
size at most \(g\) and polynomially bounded \(d\), the
[linear check](carry-return-linear.md) also allows growing caps with
\((d+1)\log(2+d+g)=o(n)\). Indeed there are \(O(n(d+1)^2)\) histories
and \(O(n(d+1))\) equations, and ordinary online parsing costs only
polynomial overhead in \(n,g\) per history outside these checks.

The [tests](test_carry_return_roles.py) compare labelled roles on all
Catalan rows through width seven to direct particle positions. For a
literal lap, [the measurement tool](carry_return_role_measure.cpp)
prints \(n,d,p\), then the maxima over sites for \(A,Z\) and each
observed role. Each line ends with the number of distinct factors,
factor length and zero-based site at the maximum ratio. The
[measurement tests](test_carry_return_role_measure.py) use literal
sets of factors. Example commands follow.

~~~sh
python3 -c 'from carry_return_roles import Roles; from carry_return_pooled import Pooled; print(Pooled(128, circuit=Roles).packed(8))'
g++ -std=c++17 -O3 carry_return_role_measure.cpp -o /tmp/roles
/tmp/roles 69 2
~~~

For \(d=2\), the largest individual role score and the excess score
are both below the unsplit gap score at all four widths.

| \(n\) | \(p\) | \(A\) | \(Z\) | largest role | \((c,b,x,y)\) | site |
|---:|---:|---:|---:|---:|:---:|---:|
| 31 | 115318 | 31110/18 | 14444/28 | 38856/57 | 2,1,0,0 | 15 |
| 35 | 201661 | 61728/19 | 40570/56 | 67118/59 | 2,1,0,0 | 15 |
| 50 | 439822 | 152801/28 | 136663/56 | 150035/47 | 0,1,0,0 | 33 |
| 69 | 1125011 | 297057/29 | 263769/68 | 289242/51 | 0,1,0,0 | 33 |

This compares the largest separate word. The larger number of words
and terms per check can make the role counter slower at these sizes.
