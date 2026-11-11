"""Certify scope-graph lower bounds and test a necessary-edge layout heuristic.

Complete canonical laps are paid diagnostic inputs. Neither the forced
graph nor its fill layout is claimed to be a counting algorithm.
"""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import normalize_to_section
from scope_recombination import (
    fill_layout, forced_graph, interval_blocks, minor_degree_bound,
    verify_edge, verify_minor,
)
from sparse_scope_audit import reference_orbit, serializable
from sparse_scope_filters import ScopeLimit, scope_closure, scope_features, scope_projection
from window_hull_span_audit import streaming_erasure


DEFAULT_WIDTHS = list(range(6,17))+[20,24,27,32,34,40,44,46,48]


def audit(widths=DEFAULT_WIDTHS, orbit_cap=200000, graph_cap=40000000,
          erasure_cap=200000, hull_cap=2000000, closure_cap=1000000):
    profiles, references = [], []
    erasures, suspensions = {}, {}
    for n in widths:
        if not 1 <= n < 256:
            raise ValueError('the byte-packed reference audit requires 1 <= width < 256')
        orbit, digest = reference_orbit(n, orbit_cap)
        members = {tuple(x) for x in orbit}
        references.append({'width':n, 'period':len(orbit), 'orbit_sha256':digest,
                           'literal_sweeps':len(orbit), 'literal_gates':len(orbit)*(n-1)})
        for offset in range(min(2,n)):
            result = forced_graph(orbit, interval_blocks(n,2,offset), graph_cap)
            count = len(result['blocks'])
            path = [(i,i+1) for i in range(count-1)]
            erodible_edges, promised_edges = list(path), list(path)
            for witness in result['witnesses']:
                assert verify_edge(members,result['blocks'],witness)
                a,b = witness['source_phases']
                assert witness['positives'] == (tuple(orbit[a]),tuple(orbit[b]))
                negative = witness['negative']
                if negative not in erasures:
                    erasures[negative] = streaming_erasure(negative,erasure_cap)
                witness['erasure'] = erasures[negative]
                if n>16:
                    if negative not in suspensions:
                        suspensions[negative] = normalize_to_section(negative)
                    witness['suspension'] = suspensions[negative]
                else:
                    witness['suspension'] = {'status':'not_applicable'}
                erodible = witness['erasure'].get('core') == 0
                promised = erodible and witness['suspension']['status'] == 'in_suspension'
                witness['certified_erodible'] = erodible
                witness['certified_erodible_suspension'] = promised
                if erodible:
                    erodible_edges.append(witness['blocks'])
                if promised:
                    promised_edges.append(witness['blocks'])
            result['offset'] = offset
            result['orbit_sha256'] = digest
            result['bounds'] = {}
            for name, edges in [('catalan',result['edges']),('erodible',erodible_edges)]:
                bound = minor_degree_bound(count,edges)
                assert verify_minor(count,edges,bound)
                result['bounds'][name] = {'edges':edges,**bound}
            if n>16:
                bound = minor_degree_bound(count,promised_edges)
                assert verify_minor(count,promised_edges,bound)
                result['bounds']['erodible_suspension'] = {'edges':promised_edges,**bound}
            layout,description = fill_layout(n,result['blocks'],result['edges'])
            result['fill_layout'] = description
            if n<=16:
                tables = [set() for _ in layout.scopes]
                for state in orbit:
                    for table,feature in zip(tables,scope_features(state,layout.scopes,True)):
                        table.add(feature)
                try:
                    projection = scope_projection(layout,tables,hull_cap)
                    result['supplied_table_hull'] = {
                        **{k:v for k,v in projection.items() if k!='image_tables'},
                        'status':'complete', 'canonical_exact':projection['states']==len(orbit)}
                except ScopeLimit as error:
                    result['supplied_table_hull'] = {'status':'cap','capped_work':error.work}
                closure = scope_closure(layout,work_cap=closure_cap,stop_above=len(orbit))
                result['learned_layout_root_closure'] = serializable(closure)
                if closure['status']=='complete':
                    assert closure['states'] == len(orbit)
                    assert closure['terminal_states'] == sum(x[-1] for x in orbit)
                result['table_construction_scope_values'] = len(orbit)*len(layout.scopes)
                result['table_construction_coordinate_values'] = len(orbit)*sum(map(len,layout.scopes))
            profiles.append(result)
            print(json.dumps({'width':n,'offset':offset,'status':result['status'],
                              'edges':len(result['edges']),
                              'bag_lower_bounds':{k:v['bag_size_lower_bound']
                                                  for k,v in result['bounds'].items()}}),flush=True)
    directory = Path(__file__).resolve().parent
    sources = ('scope_recombination.py','scope_recombination_audit.py','sparse_scope_audit.py',
               'sparse_scope_filters.py','window_hull_span.py','window_hull_span_audit.py',
               'canonical_membership.py','arithmetic_return_family.py','scalar_counter.py',
               'snaperz.py','sixteen_section.py')
    return {'profiles':profiles,'references':references,
            'caps':{'orbit_sweeps':orbit_cap,'graph_units':graph_cap,'erasure_sweeps':erasure_cap,
                    'hull_units':hull_cap,'closure_units':closure_cap},
            'work':{'reference_sweeps':sum(r['literal_sweeps'] for r in references),
                    'reference_gates':sum(r['literal_gates'] for r in references),
                    'graph_units':sum(r['work_units'] for r in profiles),
                    'graph_encoding_cells':sum(r['encoding_cells'] for r in profiles),
                    'unique_erasure_queries':len(erasures),
                    'erasure_sweeps':sum(r['literal_sweeps'] for r in erasures.values()),
                    'erasure_gates':sum(r['literal_gates'] for r in erasures.values()),
                    'capped_erasure_queries':sum(r.get('status')=='cap' for r in erasures.values()),
                    'unique_suspension_queries':len(suspensions),
                    'normalization_sweeps':sum(r['normalization_sweeps'] for r in suspensions.values()),
                    'normalization_gates':sum(r['normalization_gates'] for r in suspensions.values()),
                    'suspension_decode_gates':sum(r['decode_work']['gate_evaluations']
                                                  for r in suspensions.values())},
            'scope':['finite necessary bag-size lower bounds, not an asymptotic counting lower bound',
                     'each lower bound applies to every exact scope layout in the stated domain',
                     'the full canonical lap supplies both positive and negative labels',
                     'selected erasure-capped witnesses give no erodible-domain edge',
                     'one foreign splice per block pair is retained; promise graphs may miss other witnesses',
                     'a completed graph search does not assert that missing edges suffice',
                     'learned layouts and closure thresholds use the fully computed reference orbit',
                     'graph units exclude polynomial input validation, encoding, and certificate checks'],
            'source_sha256':{name:hashlib.sha256((directory/name).read_bytes()).hexdigest()
                             for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--widths',type=int,nargs='+',default=DEFAULT_WIDTHS)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(args.widths),indent=2)+'\n')
