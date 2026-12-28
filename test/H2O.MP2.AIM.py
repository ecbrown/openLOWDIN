#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of a run with a post-SCF total (MP2): refused loudly, nothing written, calculation unharmed."""

import os
import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim


def references():
    # RHF/STO-3G of this geometry from PySCF, independent of openLOWDIN: -74.9583266542 (MP2 correction -0.0336565565)
    return {"SCF energy": [-74.9583266542, 1E-6],
            "refusal printed in the output": [1.0, 0.0],
            "refusal names the method": [1.0, 0.0],
            "refusal receipt written": [1.0, 0.0],
            "wfx file written": [0.0, 0.0],
            "aimh5 file written": [0.0, 0.0]}


def readValues(values, name):
    values["SCF energy"] = test.getSCFTotalEnergy(name)
    with open(name + ".out", "r") as handle:
        text = handle.read()
    values["refusal printed in the output"] = 1.0 if "AIM EXPORT REFUSED" in text else 0.0
    values["refusal names the method"] = 1.0 if "post-SCF correction (MP2)" in text else 0.0
    directory = os.path.abspath(name + ".aimexport")
    values["refusal receipt written"] = 1.0 if os.path.isfile(os.path.join(directory, name + ".aim-refusal.txt")) else 0.0
    values["wfx file written"] = 1.0 if os.path.isfile(os.path.join(directory, name + ".in.wfx")) else 0.0
    values["aimh5 file written"] = 1.0 if os.path.isfile(os.path.join(directory, name + ".in.aimh5")) else 0.0


if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName)
    test.performTest(testName, references, readValues)
