#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of the SCF reference of an MP2 run, requested explicitly: labelled, with the SCF energy."""

import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim


def references():
    # RHF/STO-3G of this geometry from PySCF, independent of openLOWDIN: -74.9583266542 (MP2 correction -0.0336565565)
    refs = {"SCF energy": [-74.9583266542, 1E-6],
            "energy tag minus SCF energy": [0.0, 1E-9],
            "label says SCF reference": [1.0, 0.0],
            "manifest present": [1.0, 0.0]}
    refs.update(aim.commonReferences())
    return refs


def readValues(values, name):
    scf = test.getSCFTotalEnergy(name)
    values["SCF energy"] = scf
    values.update(aim.commonValues(name))
    text = aim.readText(aim.exportPath(name))
    values["energy tag minus SCF energy"] = aim.scalarReal(text, "Energy = T + Vne + Vee + Vnn", aim.BIG) - scf
    method = aim.scalarText(text, "AIM Operator Method", "")
    model = aim.scalarText(text, "Model", "")
    values["label says SCF reference"] = 1.0 if ("SCF reference of a MP2 run" in method
                                                 and "SCF reference of a MP2 run" in model) else 0.0
    values["manifest present"] = 1.0 if aim.manifest(text) is not None else 0.0


if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName, scfReference=True)
    test.performTest(testName, references, readValues)
