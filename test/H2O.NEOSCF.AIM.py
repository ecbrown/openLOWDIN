#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of NEO-RHF water with one quantum proton plus fixed O and H charges."""

import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim


def references():
    refs = {"NEO-HF energy": [-74.8412496356298, 1E-8],
            "reference centres": [1.0, 0.0],
            "classical charges": [9.0, 1E-12],
            "net charge": [0.0, 1E-12],
            "nuclear_repulsion minus native": [0.0, 1E-11],
            "one_electron minus native": [0.0, 1E-11],
            "two_electron minus native": [0.0, 1E-11],
            "kinetic_s2 minus native": [0.0, 1E-11],
            "fixed_s2 minus native": [0.0, 1E-11],
            "coulomb_s1_s2 minus native": [0.0, 1E-11]}
    refs.update(aim.commonReferences())
    return refs


def readValues(values, name):
    values["NEO-HF energy"] = test.getSCFTotalEnergy(name)
    values.update(aim.commonValues(name))
    text = aim.readText(aim.exportPath(name))
    terms = (aim.manifest(text) or (None, None, {}))[2]
    native = aim.nativeComponents(name + ".out")
    audited = aim.nativeAuditedTerms(name + ".out")
    kinetic = {n[0]: v for n, v in native["kinetic"]}
    fixed = {n[0]: v for n, v in native["fixed"]}
    hartree = {frozenset(n): v for n, v in native["hartree"]}
    for key in ("nuclear_repulsion", "one_electron", "two_electron"):
        values[key + " minus native"] = terms.get(key, aim.BIG) - audited[key]
    values["kinetic_s2 minus native"] = terms.get("kinetic_s2", aim.BIG) - kinetic["H_1"]
    values["fixed_s2 minus native"] = terms.get("fixed_s2", aim.BIG) - fixed["H_1"]
    values["coulomb_s1_s2 minus native"] = terms.get("coulomb_s1_s2", aim.BIG) - hartree[frozenset(("E-", "H_1"))]
    values["reference centres"] = float(len(aim.referenceCentres(text)))
    charges = aim.nuclearCharges(text)
    centres = {row[0] for row in aim.referenceCentres(text)}
    values["classical charges"] = sum(z for i, z in enumerate(charges, start=1) if i not in centres)
    values["net charge"] = aim.scalarReal(text, "Net Charge", aim.BIG)


if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName)
    test.performTest(testName, references, readValues)
