"""Calculate TDB and DAT equilibria, then edit and regenerate an MQM DAT."""

import argparse
from importlib.resources import files
from pathlib import Path

from tinydb import where

from pycalphad import Database, equilibrium, variables as v


def equilibrium_at(database, components, temperature, composition):
    conditions = {v.N: 1, v.P: 101325, v.T: temperature}
    conditions.update({v.X(element): amount for element, amount in composition.items()})
    return equilibrium(database, components, list(database.phases), conditions)


def show_result(label, result):
    phases = {str(phase): float(fraction)
              for phase, fraction in zip(result.Phase.values.flat, result.NP.values.flat)
              if phase and fraction > 1e-8}
    print(f"{label}: {result.GM.item():.6f} J/mol-atoms, {phases}")


def main(output):
    databases = files("pycalphad.tests.databases")
    oxide = Database(databases.joinpath("alfeo.tdb"))
    show_result("TDB oxide", equilibrium_at(oxide, ["AL", "FE", "O", "VA"],
                                           500, {"FE": 0.2, "O": 0.6}))

    salt = Database(databases.joinpath("KF-NIF2_switched.dat"))
    components = ["F", "K", "NI"]
    composition = {"F": 0.6, "K": 0.2}
    initial = equilibrium_at(salt, components, 1600, composition)
    show_result("DAT molten salt", initial)

    output.mkdir(parents=True, exist_ok=True)
    salt.to_file(output / "regenerated.dat", fmt="dat", preserve_source=False)
    regenerated = Database(output / "regenerated.dat")
    show_result("Regenerated DAT", equilibrium_at(regenerated, components, 1600, composition))

    interaction = salt.search(where("parameter_type") == "MQMX")[0]
    salt._parameters.update({"parameter": interaction["parameter"] + 2000},
                            doc_ids=[interaction.doc_id])
    salt.to_file(output / "edited.dat", fmt="dat")
    reloaded = Database(output / "edited.dat")
    show_result("Edited DAT", equilibrium_at(reloaded, components, 1600, composition))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Directory for the two exported DAT files")
    main(parser.parse_args().output)
