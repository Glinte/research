import pytest

from window_refinement import TemplateBudgetExceeded, WindowTemplate, construct
from template_synthesis import ExactSystem, catalan_domain
from snaperz import states, sweep


@pytest.mark.parametrize('window', [(0, 1, 2), (0, 2, 4), (1, 2, 4), (0, 3, 5)])
def test_window_language_and_equations(window):
    diagram, domain = catalan_domain(6, color=0)
    template = WindowTemplate(diagram, domain, *window)
    expr, _ = template.instantiate([0] * template.variables)
    assert expr == domain
    symbolic, _ = template.equations()
    direct = ExactSystem(template.variables)
    for x in states(6):
        if diagram.evaluate(domain, x) is None:
            continue
        row = template.path_features(sweep(x))
        for j, value in template.path_features(x).items():
            row[j] = row.get(j, 0) - value
        direct.add(row)
    assert len(symbolic.pivots) == len(direct.pivots)


@pytest.mark.parametrize('order,modular', [('early', False), ('shortlist', False), ('shortlist', True)])
def test_window_constructor_without_scalar_orbit(monkeypatch, tmp_path, capsys, order, modular):
    import snaperz
    from distance_certificate import verify_file

    def forbidden(*args):
        raise AssertionError('constructor cannot enumerate states or scalar orbit')

    monkeypatch.setattr(snaperz, 'states', forbidden)
    monkeypatch.setattr(snaperz, 'sweep', forbidden)
    path = tmp_path / 'window.json'
    result = construct(8, max_variables=400, output=path, order=order, modular=modular)
    assert result['stage'] == 'solved'
    assert result['peak_variables'] < 250
    assert verify_file(path)['period'] == 30


def test_window_limits_and_validation(capsys):
    diagram, domain = catalan_domain(6, color=0)
    with pytest.raises(TemplateBudgetExceeded):
        WindowTemplate(diagram, domain, 0, 3, 5, max_variables=30)
    with pytest.raises(ValueError):
        WindowTemplate(diagram, domain, 0, 2, 2)
    assert construct(8, max_variables=400, max_solves=1)['stage'] == 'solve_limit'
    assert construct(8, max_variables=20)['stage'] == 'variable_limit'


def test_countdown_lift_when_domain_is_already_one_cycle():
    from pathlib import Path
    from distance_certificate import load
    from template_synthesis import Template, first_state, select_value

    diagram, labelled, _, _ = load(Path(__file__).parent / 'certificates' / 'round37-L14.json')
    domain = diagram.membership(labelled)
    diagram.collect(domain)
    minimal, _ = Template(diagram, domain).equations(countdown=True)
    assert minimal.inconsistent
    template = WindowTemplate(diagram, domain, 2, 7, 12)
    invariants, _ = template.equations()
    assert len(invariants.pivots) == template.variables
    countdown, _ = template.equations(countdown=True)
    assert not countdown.inconsistent
    expr, scale = template.instantiate(countdown.solution())
    assert scale == 1
    expr = diagram.shift(expr, -diagram.evaluate(expr, (14,) + (0,) * 13))
    midpoint, _ = select_value(diagram, expr, 99)
    assert diagram.verify(expr, 198, first_state(diagram, midpoint))
