"""Tests for the ChemSage DAT parser.

Purpose: Verify DAT syntax handling and selected parser semantic contracts.
Created: Pre-existing; provenance header added 2026-10-10.
Authoring agent/model: Original authors unknown; header and MQMQA semantic
    contracts added by gpt-5.6-sol.
Rationale: Keep parser-level meaning independently testable from model and solver
    behavior.
Inputs: Synthetic token streams and packaged ChemSage DAT fixtures.
Outputs: Pytest pass/fail results; no side effects.
"""

import math
from importlib.resources import files
import re

import pytest

from pycalphad import Database, Model, variables as v
from pycalphad.io.cs_dat import Endmember, Phase_CEF, TokenParser, TokenParserError, _species, parse_header
from pycalphad.tests.fixtures import load_database, select_database


EXPECTED_DIXON_RECIPROCAL_ENERGY = -4500.0
EXPECTED_SWITCHED_COORDINATIONS = (3.0, 6.0, 3.0, 3.0)


@pytest.mark.parametrize("separator", [" ", ""])
def test_chemsage_preserves_stoichiometric_dummy_markers(separator):
    source = files("pycalphad.tests.databases").joinpath("Shishin_Fe-Sb-O-S_slag.dat").read_text()
    source = re.sub(r"[ \t]+#$", separator + "#", source, flags=re.MULTILINE)
    dbf = Database.from_string(source, fmt="dat")

    assert dbf.phases["S"].model_hints["chemsage_dummy"] is True
    assert "chemsage_dummy" not in dbf.phases["SLAG-LIQ"].model_hints


def test_chemsage_mqm_species_separates_bracketed_charge_from_elements():
    iron = _species(("FE[3+]", 3))
    assert iron.constituents == {"FE": 1}
    assert iron.charge == 3


@pytest.mark.parametrize("electrons", [False, True])
def test_chemsage_cef_label_charge_requires_an_electron_column(electrons):
    dbf = Database()
    elements = ["TI", "O"] + (["E(1)"] if electrons else [])
    endmember = Endmember("TIO2", 1, [1, 2] + ([-1] if electrons else []), [])
    phase = Phase_CEF("RUTILE", "SUBL", [endmember], [1, 2], [["TI[4+]"], ["O[2-]"]],
                      [(1, 1)], [], None, None)
    phase.insert(dbf, elements, [1], [1])

    titanium, oxygen = (next(iter(sublattice)) for sublattice in dbf.phases["RUTILE"].constituents)
    assert titanium.name == "TI[4+]"
    assert titanium.constituents == {"TI": 1}
    assert (titanium.charge, oxygen.charge) == ((4, -2) if electrons else (0, 0))


@pytest.mark.parametrize("parameter_type", ["MQMG", "MQMX"])
def test_chemsage_export_round_trips_and_retains_an_energy_edit(tmp_path, parameter_type):
    original = files("pycalphad.tests.databases").joinpath("Shishin_Fe-Sb-O-S_slag.dat").read_text()
    dbf = Database.from_string(original, fmt="dat")
    assert dbf.to_string(fmt="dat") == original

    parameter = next(p for p in dbf._parameters.all() if p["parameter_type"] == parameter_type)
    dbf._parameters.update(
        {"parameter": parameter["parameter"] + 2000 + v.T / 10}, doc_ids=[parameter.doc_id],
    )
    exported_filename = tmp_path / "edited.dat"
    dbf.to_file(exported_filename, fmt="dat")
    reread = Database(exported_filename)

    evaluated = reread._parameters.get(doc_id=parameter.doc_id)["parameter"]
    for temperature in (800, 1100):
        expected = parameter["parameter"].subs({v.T: temperature}) + 2000 + temperature / 10
        assert float(evaluated.subs({v.T: temperature})) == pytest.approx(float(expected))
    assert reread.phases == dbf.phases
    assert reread.species == dbf.species


def test_chemsage_export_rejects_an_unrepresentable_energy_edit(tmp_path):
    original = files("pycalphad.tests.databases").joinpath("Shishin_Fe-Sb-O-S_slag.dat").read_text()
    dbf = Database.from_string(original, fmt="dat")
    parameter = next(p for p in dbf._parameters.all() if p["parameter_type"] == "MQMX")
    dbf._parameters.update(
        {"parameter": parameter["parameter"] + v.N}, doc_ids=[parameter.doc_id],
    )
    target = tmp_path / "existing.dat"
    target.write_text(original)
    with pytest.raises(ValueError, match="DAT export at line .* cannot represent term"):
        dbf.to_file(target, fmt="dat", if_exists="overwrite")
    assert target.read_text() == original


@select_database("Kaye_Pd-Ru-Tc-Mo.dat")
def test_chemsage_ideal_gas_uses_pressure_reference(load_database):
    dbf = load_database()
    gas, = [phase.name for phase in dbf.phases.values()
            if phase.model_hints.get("chemsage_ideal_gas")]
    model = Model(dbf, sorted(dbf.elements), gas)
    gas_species = model.site_fractions[0]
    state = {y: float(y == gas_species) for y in model.site_fractions}
    state[v.T] = 2500
    low = float(model.GM.subs({**state, v.P: 101325}))
    high = float(model.GM.subs({**state, v.P: 202650}))
    assert high - low == pytest.approx(float(v.R) * 2500 * math.log(2) / gas_species.species.number_of_atoms)


def _find_parameter(dbf, phase_name, parameter_type, constituent_array):
    matches = [
        parameter
        for parameter in dbf._parameters.all()
        if parameter["phase_name"] == phase_name
        and parameter["parameter_type"] == parameter_type
        and parameter["constituent_array"] == constituent_array
    ]
    assert len(matches) == 1
    return matches[0]


@pytest.mark.parametrize(
    ("extras", "blank_lines"),
    [("", ""), ("  7  8", ""), ("\t7   8  9   ", "\n  \t")],
)
def test_parse_header_discards_only_second_line_extra_tokens(extras, blank_lines):
    toks = TokenParser(
        "title\n"
        f"2 1 1 0{extras}\n"
        f"{blank_lines}AL NI\n"
        "26.9815 58.6934\n"
        "2 1 2\n"
        "2 3 4\n"
    )

    assert toks.parse(str) == "title"
    header = parse_header(toks)

    assert header.list_soln_species_count == [1]
    assert header.num_stoich_phases == 0
    assert header.pure_elements == ["AL", "NI"]
    assert header.pure_elements_mass == [26.9815, 58.6934]
    assert header.gibbs_coefficient_idxs == [1, 2]
    assert header.excess_coefficient_idxs == [3, 4]


def test_parse_header_extras_do_not_hide_later_malformed_line():
    toks = TokenParser("title\n1 1 1 0 7 8\nAL\nnot-a-mass\n")

    assert toks.parse(str) == "title"
    with pytest.raises(TokenParserError, match="not-a-mass"):
        parse_header(toks)


@select_database("2026-Dixon-Na-K-Cl-I.dat")
def test_subq_parser_preserves_reciprocal_parameter_semantics(load_database):
    dbf = load_database()
    phase = dbf.phases["MSCL"]
    species = {item.name: item for item in dbf.species}
    # The doubled charge suffixes are the lookup keys currently emitted from
    # this fixture's already charged labels, not a canonical naming claim.
    na = species["NA+1+1.0"]
    k = species["K+1+1.0"]
    cl = species["CL-1.0"]
    iodine = species["I-1.0"]

    mqmqa_hints = phase.model_hints["mqmqa"]
    assert mqmqa_hints["type"] == "SUBQ"
    assert mqmqa_hints["chemical_groups"] == {
        "cations": {na: 1, k: 1},
        "anions": {cl: 1, iodine: 1},
    }
    assert phase.constituents == (frozenset({na, k}), frozenset({cl, iodine}))
    assert {
        item.name: (item.charge, item.constituents)
        for item in (na, k, cl, iodine)
    } == {
        "NA+1+1.0": (1.0, {"NA": 1.0}),
        "K+1+1.0": (1.0, {"K": 1.0}),
        "CL-1.0": (-1.0, {"CL": 1.0}),
        "I-1.0": (-1.0, {"I": 1.0}),
    }

    kcl = _find_parameter(dbf, "MSCL", "MQMG", ((k,), (cl,)))
    assert kcl["zeta"] == 6.0
    assert kcl["stoichiometry"] == [1.0, 1.0, 0.0, 0.0, 0.0]
    for temperature in (400.0, 1200.0, 2400.0):
        expected = (
            -443767.726
            + 406.397574 * temperature
            - 73.59656 * temperature * math.log(temperature)
        )
        assert float(kcl["parameter"].subs({v.T: temperature})) == pytest.approx(
            expected
        )

    reciprocal = _find_parameter(
        dbf, "MSCL", "MQMX", ((na, k), (cl, iodine))
    )
    assert reciprocal["mixing_code"] == "R"
    assert reciprocal["exponents"] == [1, 0, 0, 0]
    assert reciprocal["parameter"] == EXPECTED_DIXON_RECIPROCAL_ENERGY
    assert reciprocal["additional_mixing_constituent"] == [na, cl]
    assert reciprocal["additional_mixing_exponent"] == [1, 0, 0, 0]


@select_database("KF-NIF2_switched.dat")
def test_subg_parser_canonically_reorders_coordination_numbers(load_database):
    dbf = load_database()
    phase = dbf.phases["LIQUID2"]
    species = {item.name: item for item in dbf.species}
    k = species["K+1.0"]
    nickel = species["NI+2.0"]
    fluorine = species["F-1.0"]

    mqmqa_hints = phase.model_hints["mqmqa"]
    assert mqmqa_hints["type"] == "SUBG"
    assert mqmqa_hints["chemical_groups"] == {
        "cations": {nickel: 2, k: 1},
        "anions": {fluorine: 1},
    }
    assert phase.constituents == (
        frozenset({k, nickel}),
        frozenset({fluorine}),
    )
    assert {
        item.name: (item.charge, item.constituents)
        for item in (k, nickel, fluorine)
    } == {
        "K+1.0": (1.0, {"K": 1.0}),
        "NI+2.0": (2.0, {"NI": 1.0}),
        "F-1.0": (-1.0, {"F": 1.0}),
    }

    mixed_coordination = _find_parameter(
        dbf,
        "LIQUID2",
        "MQMZ",
        ((k, nickel), (fluorine, fluorine)),
    )
    assert tuple(mixed_coordination["coordinations"]) == EXPECTED_SWITCHED_COORDINATIONS
