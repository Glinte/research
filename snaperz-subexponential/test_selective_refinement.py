import pytest

from selective_refinement import SelectiveTemplate, selective
from template_synthesis import ExactSystem, catalan_domain
from snaperz import states, sweep


@pytest.mark.parametrize('n', [4, 5, 6])
def test_splits_preserve_language_and_equation_space(n):
    diagram, domain = catalan_domain(n, color=0)
    template = SelectiveTemplate(diagram, domain)
    inputs = [x for x in states(n) if diagram.evaluate(domain, x) is not None]
    # Follow several split generations to exercise sharing introduced by splits.
    for _ in range(4):
        symbolic, _ = template.equations()
        direct = ExactSystem(template.variables)
        for x in inputs:
            row = template.path_features(sweep(x))
            for j, value in template.path_features(x).items():
                row[j] = row.get(j, 0) - value
            direct.add(row)
        assert len(symbolic.pivots) == len(direct.pivots)
        represented, _ = template.instantiate([0] * template.variables)
        assert represented == domain
        candidates = template.candidates()
        if not candidates:
            break
        child = template.split(candidates[0])
        assert child.variables >= template.variables
        assert child.signature() != template.signature()
        template = child


def test_selective_constructor_without_scalar_orbit(monkeypatch, tmp_path, capsys):
    import snaperz
    from distance_certificate import verify_file

    def forbidden(*args):
        raise AssertionError('constructor cannot enumerate states or scalar orbit')

    monkeypatch.setattr(snaperz, 'states', forbidden)
    monkeypatch.setattr(snaperz, 'sweep', forbidden)
    path = tmp_path / 'selective.json'
    result = selective(6, beam=2, depth=20, max_solves=500, output=path)
    assert result['stage'] == 'solved'
    assert result['peak_variables'] < 83  # Full function space of the 84-state root-color domain.
    assert verify_file(path)['pulses'] == 23


def test_search_limits_do_not_claim_solution(capsys):
    result = selective(8, beam=1, depth=1, max_solves=20)
    assert result['stage'] in ('stalled', 'solve_limit')
    assert 'pulses' not in result
