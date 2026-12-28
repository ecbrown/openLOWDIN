#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of the full-active-space root of H2+ (electron plus two quantum protons): the NEO-FCI energy, the
exact decomposition of the root energy, and species-labelled pair tensors with their reconstruction."""

import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim


def references():
    refs = {"root energy": [-0.5473541984723571, 1E-9],
            "manifest total minus root energy": [0.0, 1E-10],
            "names": [1.0, 0.0],
            "electron-proton pair tensors": [2.0, 0.0],
            "proton-proton pair tensors": [1.0, 0.0],
            "rank-3 coverage not UNAVAILABLE": [0.0, 0.0],
            "net charge": [1.0, 1E-12]}
    refs.update(aim.commonReferences())
    refs.update(aim.pairDataReferences())
    return refs


def readValues(values, name):
    values["root energy"] = test.getGASSCFRootEnergy(name, 1)
    values.update(aim.commonValues(name))
    text = aim.readText(aim.exportPath(name))
    values.update(aim.pairDataValues(text))
    terms = (aim.manifest(text) or (None, None, {}))[2]
    values["manifest total minus root energy"] = terms.get("total", aim.BIG) - values["root energy"]
    expected = {"one_electron", "kinetic_s2", "kinetic_s3", "pair_s1_s2", "pair_s1_s3", "pair_s2_s3", "total"}
    values["names"] = 1.0 if set(terms) <= expected and {"kinetic_s2", "pair_s1_s2", "total"} <= set(terms) else 0.0
    coverage = aim.coverageRecords(text)
    sel = [c for c in coverage if c["kind"] == "ROOT_NATURAL_ORBITALS" and c["rank"] == 2 and c["status"] == "AVAILABLE"]
    values["electron-proton pair tensors"] = float(len([c for c in sel if c["legs"][0] == "E-" and c["legs"][1] != "E-"]))
    values["proton-proton pair tensors"] = float(len([c for c in sel if c["legs"][0] != "E-" and c["legs"][0] != c["legs"][1]]))
    values["rank-3 coverage not UNAVAILABLE"] = float(len([c for c in coverage if c["rank"] == 3 and c["status"] != "UNAVAILABLE"]))
    values["net charge"] = aim.scalarReal(text, "Net Charge", aim.BIG)


if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName)
    test.performTest(testName, references, readValues)
