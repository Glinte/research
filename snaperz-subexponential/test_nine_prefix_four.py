import unittest
from collections import Counter

from nine_prefix_four_audit import reference
from nine_prefix_four_controller import compiled_rules, count_until_core, first_core_return, program


class NinePrefixControllerTests(unittest.TestCase):
    def test_complete_unbounded_controller(self):
        rules, bulk = compiled_rules()
        self.assertEqual(len(rules),63)
        self.assertEqual(sum(r.pre_states for r in rules.values())+bulk.pre_states,256)
        classes=Counter(sum(d<0 for d in program(mode).drift) for mode in rules)
        self.assertEqual(classes,Counter({0:35,1:16,2:12}))
        self.assertEqual(max(len(program(mode).phases) for mode in rules),20)
        for mode in rules:
            for large in (17,18,40):
                point=tuple(mode[1] if i==mode[0] else large for i in range(5))
                self.assertEqual(count_until_core(*point),reference(point,ordinary=True))

    def test_competing_exit_guards(self):
        plan=program((1,2))
        self.assertEqual(plan.drift,(4,0,-4,4,-4))
        self.assertEqual(plan.guard,(26,0,36,35,24))
        for c,e in ((36,100),(100,24),(100,88),(37,25),(101,25),(37,101)):
            point=(26,2,c,35,e)
            self.assertEqual(count_until_core(*point),reference(point,ordinary=True))

    def test_binary_competitors(self):
        huge=2**1000
        for c,e in ((100,huge),(huge,100)):
            point=(huge,2,c,huge,e)
            self.assertEqual(count_until_core(*point),reference(point,cap=2000))

    def test_primitive_bulk_and_core_returns(self):
        for point in ((11,17,17,17,2),(11,18,17,17,2),(100,100,100,100,100)):
            self.assertEqual(count_until_core(*point),reference(point,ordinary=True))
        self.assertEqual(count_until_core(11,17,17,17,2)['prefix_returns'],1)
        for point in ((1,1,1,1,1),(37,35,36,6,13),(82,70,53,6,13)):
            self.assertEqual(first_core_return(*point),reference(point,ordinary=True,positive=True))

    def test_guards(self):
        for point in ((0,1,1,1,1),(1,-1,1,1,1),(True,1,1,1,1)):
            with self.assertRaises(ValueError):count_until_core(*point)
        with self.assertRaises(ValueError):first_core_return(100,100,100,100,100)


if __name__ == '__main__':
    unittest.main()
