# The universal cap-six scanner lies in the stopped root basin

Take any of the [cap-six programs](frontier-six.md) and any clean
circuit input. Write D for the tape length including the marker and
i=542(D-1) for the position of the fixed zero in the section code.
Number physical sites from zero.

**Theorem.** The set of sites occupied at least once on the ordinary
cycle is either [0,i+8] or [0,i+9], inclusive. Thus every simulated
state is in the [stopped root basin](peak-gap-stopped.md). In
particular, it can be reached from the packed root by choosing
between ordinary and stopped sweeps. This permits exactly the
two-choice control used in the memoryless mass quotient. It does
not show reachability by ordinary sweeps alone.

The [linear-space period reduction](frontier-rotor.md) consequently
holds even on that basin with occupancy cap six and terminal silence.
The same is true of the [period spectrum](period-spectrum.md) at the
unextended widths. Appending a separate silent component could break
the basin promise. The [width adjustment](scanner-width.md) instead
changes the program itself.

## 1. Retimed observations

Use the [site observation calculation](frontier-balanced.md#3-silence-and-a-uniform-occupancy-bound)
with the indicator of positive occupancy. It works after summing
over a whole lap, which is enough here. The first two physical sites
are positive at a section visit. Each site j with 2<=j<i takes a
positive value since the corresponding section letter is positive.
At site i the first injection leaves one. Site i+1 takes value e+1
on an active scan where e is the first residual letter.

For sites i+2 onward we detail the lists of retimed words to avoid
counting an unreachable local phase. Write A for ordinary sweep,
I for its inverse, J for adding one at the head and then sweeping,
and K for the tail triangle. One scan with tape letter a has one
active section of head 2+a and 541 inactive sections of head one.
At the active section the residual triangle after the fixed zero
is B=(e,I Z), with Z the current register, padded with zeros.
Write Y=J^a(0 || Z). At the positions of interest the active
section contributes

    I B, B, J^u(0 || Z) for 0<=u<=a, and A Y.

The next triangle is A^3 Y by the
[section identities](frontier-rotation.md#2-passing-positive-entries-and-meeting-a-zero).
Indeed the new residual code is C R(a,b), with K b=Z, K R(a,b)=A Y
and K C=A^2 K. An inactive section of triangle V contributes
I V, V, A V and advances the triangle by three sweeps. Thus the
541 inactive sections contribute A^h Y for h=2 through 1624.
The next active triangle is A^1626 Y. Take its initial two tests
here instead of the current pair I B, B, which is valid cyclically.

One letter therefore contributes exactly the following list.

* J^u(0 || Z) for 0<=u<a.
* A^h Y for 0<=h<=1626.

These are simultaneous statements about separate site histograms.
A word in the list need not be a simultaneous physical snapshot.

## 2. Finite support check

For a=0, Y has a fixed initial zero and the rest follows the ordinary
orbit of Z. The outgoing letter is zero and the next register is
A^1627 Z. For a>0, the new output is the head of A^1626 Y and
the new register is A applied to its tail. As in the
[register verifier](frontier_six_register.py), every local orbit
used here closes within 500 steps, so every phase of it occurs in
the list. Padding after its Catalan support stays empty. This also
explains why a positive run of any number of zero letters needs
only a single orbit union and a modular phase update.

The [support calculation](scanner_basin.py) takes the union over
each of the 30 safe instruction inputs, numbering register states
by A+2B and starting sites at zero relative to i+2.

| Instruction | Register index | Input bit | Sites visited |
| --- | ---: | ---: | --- |
| Ordinary A exchange | 2 | 1 | 0 through 7 |
| Ordinary B exchange | 1 | 1 | 0 through 7 |
| All other safe cases | | | 0 through 6 |

The all-zero marker contributes only within 1 through 6.
Every tape has instructions, and all their inputs are safe by
the simulation theorem. Taking the union proves the site claim.
The stopped basin criterion now applies since no site before an
occupied site is permanently empty.

Run `python3 -m unittest test_scanner_basin test_frontier_six_register`.
The [tests](test_scanner_basin.py) check all 30 cases and the marker.
