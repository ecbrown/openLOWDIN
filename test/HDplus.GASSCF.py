#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Compare full-active GASSCF to independent HD+ configuration interaction."""

import sys

import lowdinTestFunctions as test


def references():
    return {"ground": [-0.557082730749, 1e-9], "excited": [-0.533934690798, 1e-9]}


def read_roots(values, name):
    values["ground"] = test.getGASSCFRootEnergy(name, 1)
    values["excited"] = test.getGASSCFRootEnergy(name, 2)


if __name__ == "__main__":
    test.performTest(sys.argv[0][:-3], references, read_roots)
