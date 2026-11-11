# A third arithmetic transfer for boundary-return coverage

The next unclassified boundary paths expose another Q-free repeat.
For u>=7, A>=10 and C>=12, sixteen head-one returns send

    (1,1,u,2,2,A,C) -> (1,1,u+3,2,2,A-3,C).               (1)

The ordinary clock is 2M+21, where M=u+A+C+6, and the terminal-one
count is fifteen. The whole passage, including its endpoint, avoids
Q={(1,1,b,1,a,c,1)}. This is a proved identity on an unbounded domain,
not a fitted repeat from a finite trace.

The [certificate](seven_boundary_three_transfer.py) uses the existing exact
gate splits, bounded injection identity and bounded observation prefix.
It checks all sixteen pre-states for the Q marker and verifies endpoint,
clock and terminal count. Exhaustive branching produces three final
unbounded boxes and twenty symbolic pre-states. The endpoint's fourth
physical coordinate is two, so it is outside Q as well.

Put r=floor((A-7)/3). Every one of the r repetitions satisfies the guard:
u increases, C stays fixed, and the last pre-transfer A is at least ten.
They end at

    (1,1,u+3r,2,2,A-3r,C),      A-3r in {7,8,9},

with elapsed time r(2M+21), terminal count 15r and 16r head-one returns.
No Q visit is skipped. The implementation evaluates this passage with
one division and bounded binary arithmetic.

Three tests check the unbounded certificate, 36 independent ordinary
replays of (1), 284 replays of complete repeated passages, and a control
with a 1001-bit A. The binary control checks the proved formula; it is
not a literal simulation of that enormous passage.

This rule was found while examining the a=3 boundary cases at b residues
other than two modulo four. It is not yet used by the
[49-rule reset compiler](seven-boundary-reset-rules.md). Adding it there
requires residue domains compatible with division by both three and four,
for example modulo twelve. The next task is to prove coverage of the
new target families with that enlarged compiler. This identity alone
does not give an additional complete period family or a uniform counting
algorithm for all seven-cell states.

```sh
python seven_boundary_three_transfer.py
python -m unittest test_seven_boundary_three_transfer -q
```
