#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of clamped-nuclei RHF water: the manifest reduces to the three names AIM audits."""

import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim

AUDITED = ("nuclear_repulsion", "one_electron", "two_electron")


def references():
    refs = {"HF energy": [-76.010288769789, 1E-8],
            "unaudited manifest names": [0.0, 0.0],
            "reference centres": [0.0, 0.0],
            "quantum species": [0.0, 0.0],
            "nuclear treatment is CLAMPED": [1.0, 0.0],
            "SCF state is converged": [1.0, 0.0]}
    for name in AUDITED:
        refs[name + " minus native"] = [0.0, 1.0E-11]
    refs.update(aim.commonReferences())
    return refs


def readValues(values, name):
    values["HF energy"] = test.getSCFTotalEnergy(name)
    values.update(aim.commonValues(name))
    text = aim.readText(aim.exportPath(name))
    parsed = aim.manifest(text)
    terms = parsed[2] if parsed else {}
    native = aim.nativeAuditedTerms(name + ".out")
    for key in AUDITED:
        values[key + " minus native"] = terms.get(key, aim.BIG) - native[key]
    values["unaudited manifest names"] = float(len([k for k in terms if k not in AUDITED + ("total",)]))
    values["reference centres"] = float(len(aim.referenceCentres(text)))
    values["quantum species"] = float(len([r for r in aim.operatorSpecies(text) if r["AIM Species Kind"] != "ELECTRON"]))
    values["nuclear treatment is CLAMPED"] = 1.0 if aim.scalarText(text, "AIM Operator Nuclear Treatment") == "CLAMPED" else 0.0
    converged = aim.blocks(text, "AIM State Converged")
    values["SCF state is converged"] = 1.0 if converged and converged[0].strip() == "1" else 0.0


if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName)
    test.performTest(testName, references, readValues)
