#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of an open-shell clamped-nuclei UHF state: one orthonormal spatial orbital set with the
spin-summed 1-RDM and 2-RDM (the alpha and beta orbitals of a UHF determinant differ)."""

import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim

AUDITED = ("nuclear_repulsion", "one_electron", "two_electron")


def references():
    refs = {"UHF energy": [0.0, 1E-6],
            "unaudited manifest names": [0.0, 0.0],
            "orbitals exceed alpha plus beta orbitals": [0.0, 0.0]}
    for name in AUDITED:
        refs[name + " minus native"] = [0.0, 1.0E-11]
    refs.update(aim.commonReferences())
    refs.update(aim.pairDataReferences())
    return refs


def readValues(values, name):
    values["UHF energy"] = test.getSCFTotalEnergy(name) - REFERENCE
    values.update(aim.commonValues(name))
    text = aim.readText(aim.exportPath(name))
    values.update(aim.pairDataValues(text))
    terms = (aim.manifest(text) or (None, None, {}))[2]
    native = aim.nativeAuditedTerms(name + ".out")
    for key in AUDITED:
        values[key + " minus native"] = terms.get(key, aim.BIG) - native[key]
    values["unaudited manifest names"] = float(len([k for k in terms if k not in AUDITED + ("total",)]))
    check = aim.orbitalSetCheck(text)
    values["orbitals exceed alpha plus beta orbitals"] = max(
        0.0, check.get("exported_orbitals", aim.BIG) - check.get("alpha_orbitals", 0.0) - check.get("beta_orbitals", 0.0))


# UHF/STO-3G of this geometry from PySCF, independent of openLOWDIN (-74.362669194767, <S2> 0.753262)
REFERENCE = -74.362669194767

if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName)
    test.performTest(testName, references, readValues)
