#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of a clamped-nuclei GASSCF root (H2, CAS(2,2), classical nuclei): orthonormal spatial orbital
set, spin-summed pair density, and an exact decomposition of the root energy that reduces to the audited names."""

import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim

AUDITED = ("nuclear_repulsion", "one_electron", "two_electron")
# CASSCF(2,2)/6-31G of this geometry from PySCF, independent of openLOWDIN
ROOT_ENERGY = -1.146234423064


def references():
    refs = {"root energy": [ROOT_ENERGY, 1E-8],
            "manifest total minus root energy": [0.0, 1E-10],
            "unaudited manifest names": [0.0, 0.0],
            "pair density exported": [1.0, 0.0]}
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
    values["unaudited manifest names"] = float(len([k for k in terms if k not in AUDITED + ("total",)]))
    values["pair density exported"] = 0.0 if "<AIM Pair Density Unavailable>" in text else 1.0


if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName)
    test.performTest(testName, references, readValues)
