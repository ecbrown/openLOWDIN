#!/usr/bin/env python
# Copyright (C) 2026 Eric C. Brown
# Part of openLOWDIN; distributed under the GNU General Public License, version 3 (see LICENSE).
#
# The common orbital set of the AIM export (src/Output/AimOrbitalSet.f90) on fixed synthetic
# orbital sets: a spin-polarised or nearly closed-shell pair of spin sets gives one orthonormal
# set holding both, and a set that is not orthonormal or not finite is refused.
import os
import subprocess
import sys
import tempfile
from lowdinTestFunctions import str_green, str_red


def configValue(name, default):
    if os.path.isfile("../CONFIG"):
        with open("../CONFIG") as config:
            for line in config:
                fields = line.split("=", 1)
                if len(fields) == 2 and fields[0].strip() == name:
                    return fields[1].strip()
    return default


def main():
    compiler = configValue("FC", "gfortran").split()
    libraries = configValue("LAPACK_LIBS", "-llapack -lblas").split()
    sources = [os.path.abspath("../src/Output/AimOrbitalSet.f90"), os.path.abspath("OrbitalSet.AIM.f90")]
    with tempfile.TemporaryDirectory() as work:
        build = subprocess.run(compiler + ["-O2"] + sources + ["-o", "check"] + libraries,
                               cwd=work, capture_output=True, text=True)
        if build.returncode != 0:
            print(build.stderr)
            print(str_red(" ... NOT OK"))
            sys.exit(1)
        run = subprocess.run([os.path.join(work, "check")], capture_output=True, text=True)
    lines = run.stdout.strip().splitlines()
    if run.returncode == 0 and lines and lines[-1] == "failures 0":
        print(str_green(" ... OK"))
        sys.exit(0)
    print(run.stdout + run.stderr)
    print(str_red(" ... NOT OK"))
    sys.exit(1)


main()
