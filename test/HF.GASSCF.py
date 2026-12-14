#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Check the two equal-weight HF roots after multicomponent orbital relaxation."""

import sys

import lowdinTestFunctions as test


def references():
    return {"ground": [-99.99201221, 1e-6], "excited": [-99.94197280, 1e-6],
            "state average": [-99.9669925071, 1e-8]}


def read_roots(values, name):
    values["ground"] = test.getGASSCFRootEnergy(name, 1)
    values["excited"] = test.getGASSCFRootEnergy(name, 2)
    values["state average"] = (values["ground"] + values["excited"]) / 2


if __name__ == "__main__":
    test.performTest(sys.argv[0][:-3], references, read_roots)
