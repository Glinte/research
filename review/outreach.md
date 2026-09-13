# Unsent draft

Proposed recipient: James Propp, `james_propp@uml.edu`.
Attachment: `snaperz-review.zip` (the review packet; not this draft).
Nothing has been sent, and no review has been arranged.

Subject: Recognition question: a local permutation of Catalan compositions

Dear Professor Propp,

I am investigating an exact counting problem from a discrete piston
mechanism, reduced to the following permutation of Catalan compositions.
For a nonnegative length-n vector with total n and every prefix sum at
least its length, scan adjacent pairs left to right using

    (0,b) -> (0,b),
    (1,b) -> (b+1,0),
    (a,b) -> (a-1,b+1) for a>=2.

The main question is whether the period of (n,0,...,0) can be computed
exactly from n in exp(o(n)) time. At n=3 its cycle is
300,210,111,201,120; at n=4 the full permutation has cycle lengths 6,5,3.

Your work on whirling prompted this inquiry. We have already expressed
each gate as ordinary inverse whirling composed with a guarded swap of
the two lowest legal values. This freezes a legal zero difference and
cycles the positive differences. Ordinary-winching comparisons and
rotating-frame experiments have not yielded a counting shortcut.
Does this particular guarded/lazy action resemble a studied system or
suggest a reference or specialist?

The attached packet starts with a short self-contained definition and
includes runnable small checks. An optional appendix gives a branch-word
separation argument and a rotor-gadget obstruction using Pham's orbit
theorem. The work was developed with AI assistance and has not had
independent expert review; I am not claiming novelty or general hardness.
An identification, relevant reference, or one specific flaw would be very
helpful, without any expectation of reviewing the entire project.

Thank you for any pointer.
