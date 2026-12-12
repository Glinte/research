# A compatible two-state switch and restrictions on copying signals

Consider the active part of a [compatible extension](two-cut.md).
Its width is \(k+1\), with \(k\ge1\). Write
\[
 y_t=T_{b_t} y_{t-1},\qquad
 e_t=(y_t)_k,\qquad
 T_1=A,\quad T_0(1,z)=(1,A z).
\]
A zero input requires head one. The output is read **after** the
step. The constructions here concern the active relation. To get
an actual erodible state one also needs an erodible lower trajectory
with the prescribed terminal input.

## One longer run per two signals

Add 14 particles and use the states
\[
 s_0=(1,1,2,1,2,0,0,2,0,4,2,0,0,0,0),\qquad
 s_1=(1,1,2,1,2,0,0,3,1,2,2,0,0,0,0).
\]
Use the 50-bit block \(B=0^{15}1^{35}\) and the 155-bit block
\(C=\prod_i0^{a_i}1^{b_i}\), with ordered run pairs
\[
 (15,25),(5,21),(5,2),(19,2),(5,21),(5,30).
\]
The four transitions all visit every balanced cut. The
[certificate](frontier_pulse.py) checks this table by 410
literal active steps, starting from the displayed states.

| Start | Input | End | Output |
|---|---|---|---|
| 0 | \(B\) | 0 | \(0^8 1^{35} 0^7\) |
| 1 | \(B\) | 1 | \(0^3 1^{35} 0^{12}\) |
| 0 | \(C\) | 1 | \(0^8 1^{35} 0^{15}1^{35}0^{15}1^{35}0^{12}\) |
| 1 | \(C\) | 0 | \(0^3 1^{35} 0^{15}1^{45} 0^{15}1^{35}0^7\) |

The zero runs across any two blocks add to 15. The one runs
therefore have length 35 except for a single run of length 45
on alternate occurrences of \(C\). This holds for arbitrary
concatenations, including adjacent control blocks.

In particular, for \(r\ge0\) let \(d=155+50r\). The driver
\((CB^r)^\infty\) has primitive period \(d\) by the unique
30-run of ones. The upper observation has primitive period
\(2d\) by the unique 45-run of ones on that lap. If an erodible
lower state with this input has period \(p\), the example lifts
it to an erodible state of period \(\operatorname{lcm}(p,2d)\).
The [terminal window](terminal-window-counts.md) constraints are
significant. For example, a different active switch using a
105-bit control emits one 45-run per two controls but has an
impossible input factor `1001`. Every 29-bit window of the
displayed drivers is realizable individually at width 29, as
checked in the tests. Simultaneous realization of all those
windows on a lower orbit is open here. The switch changes
the format of the signal, so this gives no recursive doubling law.

## A signal returning unchanged

Suppose a bi-infinite compatible active trajectory satisfies
\(b_t=e_{t+h}\) for a fixed integer \(h\) and every \(t\).
Then the entire trajectory is periodic with period at most
\[
 \operatorname{Catalan}(k+1)\,2^{\max(0,h,-k-h)}.
\]

Use the [endpoint formula](peak-gap-scanner.md) giving the last
\(k\) outputs from \(y_t\). For \(h>-k\) go backwards. When
\(h>0\), store in addition the next \(h\) output bits. The
input \(b_t\) is now known, giving at most one preceding active
state by injectivity. Shift the stored bits back using \(e_t\).
For \(h\le-k\) go forwards. Store the outputs on
\([t+1+h,t-k]\), empty when \(h=-k\). Then \(b_{t+1}\)
is available and the last bit needed to update the stored string
is \(e_{t+1-k}\), again available by the endpoint formula.

In each case this gives a partial function on at most the stated
number of vertices. Every bi-infinite path in its graph is on a
cycle. Indeed any vertex reached by its infinite past must lie on
a cycle, by repetition and determinism. The same proof works with
a fixed bitwise relabeling of the output.

Consequently even a stack of compatible extensions cannot transmit
a single isolated disturbance of a periodic signal unchanged up to
a fixed time shift. One can use the proof on the product of active
states directly. For a known bottom input, forward updates go from
bottom to top. For a known bottom input and final states, inverse
updates also go from bottom to top, since intermediate bits are
read off the final states. Storing \(|h|\) bits suffices either
way. A single isolated disturbance in the resulting bottom input
would contradict periodicity. The separate
[contraction theorem](peak-gap-contraction.md) bounds periods in
towers with uniformly few breaks, allowing the transmitted signals
to change between levels.

## Extremal bits of a packet

Consider distinct equal-length binary words \(W_c\) of length
\(L\), and let \(I,J\) be the first and last positions where
the words vary. Suppose arbitrary streams of such words are accepted,
starting at any of a finite set of distinct active states \(s_x\).
On a packet \(W_c\) the state changes from \(s_x\) to
\(s_{f_c(x)}\) with each \(f_c\) a permutation. Require output
\(W_{g(c,x)}\) at fixed shift \(h\), with the output corresponding
to an input bit position \(t\) read at \(t+h\).

* For \(h<0\), the bit at \(I\) of the output word depends only
  on the old state. Compare histories with the same past. Inputs
  agree through position \(I-1\), and the bit is read by then.
* For \(h\ge1-k\), the bit at \(J\) of the output word depends only
  on the new state. Compare histories with the same end state
  and identical future controls. Undo the common suffix of the
  inputs after \(J\) by injectivity. The states now agree at
  \(J\), so the output bits agree from \(J+1-k\) onward by
  endpoint observation and the common future.

Arbitrary histories used here exist because each packet permutes
the distinguished states. For a **binary alphabet** each of
the two extremal bits determines the entire output word.
In particular at every shift, an output is determined by the
old state or by the new state.

Now index the states by the letters and ask for output
\(W_x\) of the old state. Suppose
\(\langle f_c^{-1}f_d:c,d\rangle\) is transitive. Then
\[
                    -L\le h\le-k.
\]
Indeed if \(h\ge1-k\), comparing all predecessors of the same
state forces the bit at \(J\) to be constant on the group orbits.
If \(h<-L\), reinterpret the output as the new letter with shift
\(h+L<0\). The first-bit test forces the bit at \(I\) to be
constant on orbits of \(\langle f_c f_d^{-1}:c,d\rangle\).
This group is conjugate to the previous one, by any fixed \(f_c\).
Both conclusions contradict the definition of the extremal bits.
For example the three permutations consisting of the identity
and two distinct transpositions on three letters satisfy the
transitivity hypothesis, including when each fixes its own
diagonal letter. Thus the restriction is independent of the
[diagonal collision test](peak-gap-scanner.md).

Run `python -m unittest test_frontier_pulse` for the switch,
sample repeated drivers, and explicit verification of both
graph directions on small cycles.
