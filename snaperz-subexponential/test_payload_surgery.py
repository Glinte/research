from itertools import product
import unittest

from payload_records import summarize
from payload_surgery import history,split_pair,split_label,split_retraction,History,construct_return
from payload_surgery_audit import audit_width,huge_controls,audit_canonical


def move(r,d,j):
    if d == -1:
        return r-1 if j == r else j
    if d == 0:
        return r+1 if j == r else r if j == r+1 else j
    return r+2 if j in (r,r+1) else r+1 if j == r+2 else j


class PayloadSurgeryTests(unittest.TestCase):
    def test_all_short_guards_and_first_exceptions(self):
        for length in range(8):
            for word in product((-1,0,1),repeat=length):
                levels = [0]
                for d in word:
                    levels.append(levels[-1]+d)
                start = -min(levels)
                width = start+max(levels)+2
                program = history(word)
                split = length//2
                self.assertEqual(history(word[:split]).then(history(word[split:])).guard,program.guard)
                for j in range(start,width+1):
                    at,first = j,length
                    for t,d in enumerate(word):
                        r = start+levels[t]
                        if at == r and d == 1:
                            first = min(first,t)
                        at = move(r,d,at)
                    safe = program.guard._at(j-start)
                    self.assertEqual(safe,None if first < length else at-start)
                    prefix = program.safe_prefix(j,start,width)
                    self.assertEqual(prefix,summarize(word[:first]))

    def test_independent_full_graphs(self):
        for m in range(1,6):
            audit_width(m)

    def test_huge_compressed_histories(self):
        result = huge_controls()
        self.assertLess(result['actual_silent_cycle']['work']['guard_queries'],10)
        self.assertLess(result['abstract_height_walk']['work']['guard_queries'],3000)

    def test_shared_cycle_histories(self):
        word = (1,0,-1,1,-1,-1,1)
        program = history(word)
        for begin in range(len(word)+1):
            for end in range(begin,len(word)+1):
                self.assertEqual(program.interval(begin,end).guard,history(word[begin:end]).guard)
        row = audit_canonical(11)
        self.assertLess(row['cached_work']['base_sweeps'],row['construction_work']['base_sweeps'])

    def test_section_is_not_the_smaller_sweep(self):
        for z,clock in (((1,1),3),((2,0),6)):
            row = construct_return(z)
            self.assertEqual((row['target'],row['clock']),(z,clock))

    def test_pairs_and_invalid_inputs(self):
        bad,good = split_pair((3,0,0))
        self.assertEqual((bad,good),((4,1,0,0,0),(3,1,1,0,0)))
        self.assertEqual(split_label(bad),(3,0,0))
        self.assertEqual(split_retraction(bad),good)
        for invalid in ((),(0,2),(1,0),(True,)):
            with self.assertRaises(ValueError):
                split_pair(invalid)
        with self.assertRaises(ValueError):
            split_label(good)
        with self.assertRaises(ValueError):
            History.step(1).repeated(-1)
        with self.assertRaises(RuntimeError):
            construct_return((1,),base_limit=1)


if __name__ == '__main__':
    unittest.main()
