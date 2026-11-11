import unittest
from fractions import Fraction

from checkpoint_clock_average import (
    bounded_template_certificate, clock_defects, extremal_parameters,
    extremal_states, first_zero, next_head, template, lower_prefix_certificate,
    LOWER_PREFIX, LOWER_PARTNER,
)
from recursive_invariant_obstruction import leading_one_return
from modular_invariant_obstruction import tiled_cycle_seed
from snaperz import states, sweep


class CheckpointClockAverageTests(unittest.TestCase):
    def test_static_heads_and_zero_identity_against_physical_first_returns(self):
        for n in range(2,9):
            for x in states(n):
                physical = (1,)+x
                for t in range(1,x[0]+2):
                    physical = sweep(physical)
                    self.assertEqual(physical[0]==1,t==x[0]+1)
                y = physical[1:]
                self.assertEqual(next_head(x),y[0])
                self.assertEqual(first_zero(y),x[0])
                d,e = clock_defects(x),clock_defects(y)
                self.assertEqual(3*(x[0]+1),
                    n+7-d['upper_defect']+d['upper_potential']-e['upper_potential'])
                self.assertEqual(2*(x[0]+1),5+d['lower_defect']+x[0]-y[0])

    def test_upper_zero_set_and_nonnegative_defects(self):
        for n in range(3,10):
            for x in states(n):
                d = clock_defects(x)
                z = first_zero(x)
                expected = x[1]==1 and x[2]>=1 and x==template(x[0],x[2],z-3)
                self.assertEqual(d['upper_defect']==0,expected)
                self.assertGreaterEqual(d['lower_defect'],0)
                self.assertGreaterEqual(d['upper_defect'],0)

    def test_all_cycles_obey_bounds_and_exact_equality_classification(self):
        for n in range(2,11):
            seen = set()
            observed = set()
            for x in states(n):
                if x in seen:
                    continue
                cycle,y = [],x
                while y not in seen:
                    cycle.append(y)
                    seen.add(y)
                    y = leading_one_return(y)[0]
                self.assertEqual(y,x)
                total = sum(z[0]+1 for z in cycle)
                mean = Fraction(total,len(cycle))
                self.assertGreaterEqual(mean,Fraction(5,2))
                self.assertLessEqual(mean,Fraction(n+7,3))
                self.assertEqual(3*total,(n+7)*len(cycle)
                    -sum(clock_defects(z)['upper_defect'] for z in cycle))
                if mean==Fraction(n+7,3):
                    observed.update(cycle)
                    self.assertTrue(all(extremal_parameters(z) is not None for z in cycle))
            self.assertEqual(observed,set(extremal_states(n)))

    def test_rotation_and_cardinalities_of_all_extremal_states(self):
        rows = bounded_template_certificate()
        self.assertEqual(len(rows),125)
        expected = [1,3,6,10,15,18,19,18,15,10,6,3,1]
        self.assertEqual([len(extremal_states(n)) for n in range(5,18)],expected)
        for row in rows:
            u,v,w = row['parameters']
            self.assertEqual(extremal_parameters(row['output']),(v,w,u))
        self.assertEqual(extremal_states(18),[])
        self.assertEqual(extremal_states(100),[])

    def test_large_template_parameters_and_the_four_ones_threshold(self):
        for a in (3,4,7,8,31,100):
            for b in (1,2,5,23):
                for c in (0,1,2,3,4,5,6,25):
                    x = template(a,b,c)
                    y = leading_one_return(x)[0]
                    self.assertEqual(y[:3],(b+2,1,min(c,4)+1))
                    self.assertEqual(first_zero(y),a)
                    self.assertEqual(clock_defects(y)['upper_defect']==0,c<=4)
                    if c<=4:
                        self.assertEqual(y,template(b+2,c+1,a-3))

    def test_invalid_inputs_and_width_one_exception(self):
        self.assertEqual(next_head((1,)),1)
        with self.assertRaises(ValueError):
            clock_defects((1,))
        with self.assertRaises(ValueError):
            clock_defects((0,2))
        with self.assertRaises(ValueError):
            template(0,1,0)

    def test_minimum_mean_family_carries_unrestricted_tail_dynamics(self):
        self.assertEqual(lower_prefix_certificate()['period'],5)
        for m in range(7):
            tails = [()] if m==0 else states(m)
            for tail in tails:
                y = tail
                for _ in range(2):
                    y = sweep(y)
                first,clock = leading_one_return(LOWER_PREFIX+tail)
                self.assertEqual((first,clock),(LOWER_PARTNER+y,2))
                for _ in range(3):
                    y = sweep(y)
                second,clock = leading_one_return(first)
                self.assertEqual((second,clock),(LOWER_PREFIX+y,3))
                self.assertEqual(clock_defects(first)['lower_defect'],0)
                self.assertEqual(clock_defects(second)['lower_defect'],0)

    def test_identical_minimum_clock_streams_have_different_periods(self):
        for m in (6,7,8,13,31,64):
            for tail_period in (3,4):
                x = initial = LOWER_PREFIX+tiled_cycle_seed(m,tail_period)
                orbit,clocks = [],[]
                for _ in range(2*tail_period):
                    self.assertNotIn(x,orbit)
                    orbit.append(x)
                    self.assertEqual(clock_defects(x)['lower_defect'],0)
                    x,duration = leading_one_return(x)
                    clocks.append(duration)
                self.assertEqual(x,initial)
                self.assertEqual(clocks,[2,3]*tail_period)
                self.assertEqual(sum(clocks),5*tail_period)


if __name__=='__main__':
    unittest.main()
