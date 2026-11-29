"""Solver-independent invariants for the MQMQA model.

Purpose: Verify coordinate, composition, charge, and property invariants of
    ModelMQMQA within explicitly bounded fixture states.
Created: 2026-10-10.
Authoring agent/model: gpt-5.6-sol.
Rationale: Separate direct-model checks from equilibrium-solver regressions.
Inputs: Packaged MQMQA DAT fixtures and explicit quadruplet populations.
Outputs: Pytest pass/fail results; no side effects.
"""

import numpy as np

from pycalphad import Database, variables as v
from pycalphad.models.model_mqmqa import ModelMQMQA
from pycalphad.tests.fixtures import load_database, select_database


# The fixture's stored coordination numbers have finite decimal precision.
MAX_PURE_QUADRUPLET_CHARGE_RESIDUAL = 2e-7


def _model_states(load_database):
    dbf = load_database()
    model = ModelMQMQA(dbf, ["FE", "SB", "O", "S"], "SLAG-LIQ")
    quadruplet_fractions = tuple(
        model._X_ijkl(*quadruplet) for quadruplet in model._quadruplets
    )
    interior = {
        fraction: 1.0 / len(quadruplet_fractions)
        for fraction in quadruplet_fractions
    }
    interior[v.T] = 1000.0
    return dbf, model, quadruplet_fractions, interior


def _value(expression, substitutions):
    return float(expression.subs(substitutions).n(real=True))


@select_database("KF-NIF2_switched.dat")
def test_subg_element_balance_uses_pair_records_at_k_rich_composition(load_database):
    dbf = load_database()
    model = ModelMQMQA(dbf, ["F", "K", "NI"], "LIQUID2")
    k, ni = model.cations
    fluorine, = model.anions
    state = {
        v.T: 1600,
        model._X_ijkl(k, k, fluorine, fluorine): 0.0008818067493749218,
        model._X_ijkl(k, ni, fluorine, fluorine): 0.07821999226413906,
        model._X_ijkl(ni, ni, fluorine, fluorine): 0.920898200986486,
    }
    np.testing.assert_allclose(
        [_value(model.moles(e), state) for e in ("F", "K", "NI")],
        [0.5183333333333334, 0.445, 0.036666666666666695],
        rtol=0, atol=1e-12,
    )
    np.testing.assert_allclose(_value(model.GM, state), -374074.2091883509, rtol=0, atol=0.02)


def test_subq_element_balance_counts_both_atoms_of_a_compound_constituent():
    dbf = Database()
    aluminium = v.Species("AL2+6.0", constituents={"AL": 2}, charge=6)
    chlorine = v.Species("CL-1.0", constituents={"CL": 1}, charge=-1)
    dbf.elements.update(("AL", "CL"))
    dbf.species.update((aluminium, chlorine))
    groups = {"cations": {aluminium: 1}, "anions": {chlorine: 1}}
    dbf.add_phase("LIQUID", {"mqmqa": {"type": "SUBQ", "chemical_groups": groups}}, [1])
    dbf.add_phase_constituents("LIQUID", [[aluminium.name], [chlorine.name]])
    dbf.add_parameter(
        "MQMG", "LIQUID", [[aluminium.name], [chlorine.name]], None, -8000,
        zeta=1, stoichiometry=[1, 6, 0, 0, 0], elemental_stoichiometry={"AL": 2, "CL": 6},
    )
    dbf.add_parameter(
        "MQMZ", "LIQUID", [[aluminium.name] * 2, [chlorine.name] * 2], None, None,
        coordinations=[6, 6, 1, 1],
    )
    model = ModelMQMQA(dbf, ["AL", "CL"], "LIQUID")
    state = {v.T: 1100, model.site_fractions[0]: 1}
    np.testing.assert_allclose(
        [_value(model.moles(e), state) for e in ("AL", "CL")], [0.25, 0.75],
    )
    np.testing.assert_allclose(_value(model.GM, state), -1000)


@select_database("Shishin_Fe-Sb-O-S_slag.dat")
def test_mqmqa_coordinate_normalization_and_limits(load_database):
    _, model, quadruplet_fractions, interior = _model_states(load_database)

    # The current coordinate API exposes only quadruplet normalization.
    constraints = model.get_internal_constraints()
    assert len(constraints) == 1
    np.testing.assert_allclose(_value(constraints[0], interior), 0.0, atol=1e-14)
    np.testing.assert_allclose(
        _value(
            sum(model._X_ik(cation, anion) for cation, anion in model._pairs),
            interior,
        ),
        1.0,
        atol=1e-14,
    )
    for sublattice in (model.cations, model.anions):
        np.testing.assert_allclose(
            _value(sum(model._Y_i(species) for species in sublattice), interior),
            1.0,
            atol=1e-14,
        )

    cation, anion = model.cations[0], model.anions[0]
    pure_quadruplet = model._X_ijkl(cation, cation, anion, anion)
    pure_state = {
        fraction: float(fraction == pure_quadruplet)
        for fraction in quadruplet_fractions
    }
    np.testing.assert_allclose(_value(constraints[0], pure_state), 0.0)
    np.testing.assert_allclose(
        _value(model._X_ik(cation, anion), pure_state), 1.0
    )
    np.testing.assert_allclose(_value(model._Y_i(cation), pure_state), 1.0)
    np.testing.assert_allclose(_value(model._Y_i(anion), pure_state), 1.0)

    other_cation, other_anion = model.cations[1], model.anions[1]
    assert model._X_ijkl(
        cation, other_cation, anion, other_anion
    ) == model._X_ijkl(other_cation, cation, other_anion, anion)


@select_database("Shishin_Fe-Sb-O-S_slag.dat")
def test_mqmqa_element_accounting_and_pure_coordinate_charge_residuals(
    load_database,
):
    dbf, model, quadruplet_fractions, interior = _model_states(load_database)

    np.testing.assert_allclose(
        _value(
            sum(model.moles(element) for element in ("FE", "SB", "O", "S")),
            interior,
        ),
        1.0,
        atol=1e-14,
    )
    charge_per_formula_unit = sum(
        species.charge * model._n_i(dbf, species)
        for species in model.cations + model.anions
    )
    # The largest observed pure-coordinate residual is 1.4054681e-7 because
    # the fixture stores coordination numbers at finite decimal precision.
    for active_fraction in quadruplet_fractions:
        pure_state = {
            fraction: float(fraction == active_fraction)
            for fraction in quadruplet_fractions
        }
        assert abs(_value(charge_per_formula_unit, pure_state)) <= (
            MAX_PURE_QUADRUPLET_CHARGE_RESIDUAL
        )


@select_database("Shishin_Fe-Sb-O-S_slag.dat")
def test_mqmqa_thermodynamic_properties_are_finite_at_interior_state(load_database):
    _, model, _, interior = _model_states(load_database)

    properties = {
        name: _value(getattr(model, name), interior)
        for name in ("GM", "SM", "HM", "CPM")
    }
    assert all(np.isfinite(value) for value in properties.values())
    np.testing.assert_allclose(
        properties["HM"],
        properties["GM"] + interior[v.T] * properties["SM"],
        atol=1e-10,
    )
