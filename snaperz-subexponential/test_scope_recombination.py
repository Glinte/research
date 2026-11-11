import unittest

from snaperz import states, sweep
from scope_recombination import (
    augmented_code, fill_layout, forced_graph, interval_blocks,
    minor_degree_bound, verify_edge, verify_minor,
)


class ScopeRecombinationTests(unittest.TestCase):
    def test_missing_rectangle_forces_a_distant_connection(self):
        positives = [(2,0,1,1,1,1,1,1),(1,1,1,1,1,1,2,0)]
        result = forced_graph(positives)
        self.assertEqual(result['status'],'complete')
        self.assertEqual(result['edges'],[(0,1),(0,3),(1,2),(2,3)])
        self.assertEqual(len(result['witnesses']),1)
        self.assertTrue(verify_edge(positives,result['blocks'],result['witnesses'][0]))
        bound = minor_degree_bound(4,result['edges'])
        self.assertEqual(bound['bag_size_lower_bound'],3)

    def test_full_catalan_relation_is_closed_under_every_valid_splice(self):
        for n in range(1,9):
            for size in (2,3):
                blocks = interval_blocks(n,size)
                result = forced_graph(states(n),blocks)
                self.assertEqual(result['witnesses'],[])
                self.assertEqual(result['edges'],[(i,i+1) for i in range(len(blocks)-1)])

    def test_canonical_graph_certificates_are_independently_checkable(self):
        n=16
        root=x=(n,)+(0,)*(n-1)
        orbit=[]
        while not orbit or x!=root:
            orbit.append(x)
            x=sweep(x)
        result=forced_graph(orbit)
        self.assertEqual(len(result['edges']),11)
        self.assertTrue(all(verify_edge(orbit,result['blocks'],w) for w in result['witnesses']))
        layout,description=fill_layout(n,result['blocks'],result['edges'])
        self.assertEqual(layout.width,n)
        self.assertLessEqual(max(map(len,layout.base_bags)),2*description['maximum_block_bag'])

    def test_minor_certificates_for_paths_cycles_and_cliques(self):
        for n in range(1,9):
            path=[(i,i+1) for i in range(n-1)]
            complete=[(i,j) for i in range(n) for j in range(i+1,n)]
            self.assertEqual(minor_degree_bound(n,path)['bag_size_lower_bound'],min(2,n))
            self.assertEqual(minor_degree_bound(n,complete)['bag_size_lower_bound'],n)
            if n>=3:
                cycle=path+[(0,n-1)]
                bound=minor_degree_bound(n,cycle)
                self.assertEqual(bound['bag_size_lower_bound'],3)
                self.assertTrue(verify_minor(n,cycle,bound))
                bound['branch_sets'][0].append(bound['branch_sets'][1][0])
                self.assertFalse(verify_minor(n,cycle,bound))

    def test_caps_preserve_only_certified_edges(self):
        positives=[(2,0,1,1,1,1,1,1),(1,1,1,1,1,1,2,0)]
        result=forced_graph(positives,work_cap=1)
        self.assertEqual(result['status'],'incomplete')
        self.assertTrue(all(verify_edge(positives,result['blocks'],w) for w in result['witnesses']))
        selected=forced_graph(positives,selected_pairs=[(0,3)])
        self.assertFalse(selected['all_block_pairs_requested'])
        self.assertIn((0,3),selected['edges'])

    def test_encoding_and_validation(self):
        for n in range(1,7):
            words=list(states(n))
            self.assertEqual(len(set(map(augmented_code,words))),len(words))
        self.assertEqual(interval_blocks(8,2,1),((0,1),(1,3),(3,5),(5,7),(7,8)))
        with self.assertRaises(ValueError):
            forced_graph([(1,1)],blocks=[(0,1)])
        with self.assertRaises(ValueError):
            forced_graph([(1,1)],selected_pairs=[(0,1)])


if __name__ == '__main__':
    unittest.main()
