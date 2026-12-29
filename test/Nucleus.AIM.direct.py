#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""The in-process AIM analysis gives no atomic table when a nucleus has no density maximum of its own.

HeH+ at 1.5 bohr and HF at 1.733 bohr in STO-3G have no maximum at the hydrogen. The analysis names the atom, the
nearest maximum and its distance, in either atom order, and integrates nothing. HF in 6-31G has a maximum on both
nuclei and keeps the basins recorded here. Skipped in a build without OPENLOWDIN_ENABLE_AIM_DIRECT.
"""
import json
import os
import subprocess
import sys
import tempfile

import lowdinTestFunctions as test

ANGSTROM_PER_BOHR = 0.529177210903

DECK = """% Copyright (C) 2026 Eric C. Brown
GEOMETRY
{geometry}END GEOMETRY
TASKS
method = "RHF"
END TASKS
CONTROL
readCoefficients=F
totalEnergyTolerance=1E-12
END CONTROL
"""

# name, atoms (symbol, z in bohr), basis, particles added to the electrons
HELD = (("HeH", (("He", 0.0), ("H", 1.5)), "STO-3G", -1),
        ("HHe", (("H", 1.5), ("He", 0.0)), "STO-3G", -1),
        ("FH", (("F", 0.0), ("H", 1.733)), "STO-3G", 0),
        ("HF", (("H", 1.733), ("F", 0.0)), "STO-3G", 0))
# the hydrogen's centre number and the distance of the nearest maximum, in bohr
NEAREST = {"HeH": (2, 1.494695), "HHe": (1, 1.494695), "FH": (2, 1.732937), "HF": (1, 1.732937)}
DOUBLE = (("FH631", (("F", 0.0), ("H", 1.733)), "6-31G", 0),
          ("HF631", (("H", 1.733), ("F", 0.0)), "6-31G", 0))
# the basins of HF in 6-31G by the element of the nucleus
GAMMA_N = {"F": 9.6360924348, "H": 0.3639075546}


def configValue(name, default):
    if os.path.isfile("../CONFIG"):
        with open("../CONFIG") as config:
            for line in config:
                fields = line.split("=", 1)
                if len(fields) == 2 and fields[0].strip() == name:
                    return fields[1].strip()
    return default


def deck(atoms, basis, added):
    lines = []
    for i, (symbol, z) in enumerate(atoms):
        extra = " addParticles=%d" % added if (i == 0 and added) else ""
        lines.append("e-(%s) %s 0.0 0.0 %.12f%s" % (symbol, basis, z * ANGSTROM_PER_BOHR, extra))
    for symbol, z in atoms:
        lines.append("%s dirac 0.0 0.0 %.12f" % (symbol, z * ANGSTROM_PER_BOHR))
    return DECK.format(geometry="".join(line + "\n" for line in lines))


def readText(path):
    if not os.path.isfile(path):
        return ""
    with open(path, "r", errors="replace") as handle:
        return handle.read()


def run(lowdinbin, work, name, atoms, basis, added):
    """One run with the in-process analysis: its output and its JSON record."""
    with open(os.path.join(work, name + ".lowdin"), "w") as handle:
        handle.write(deck(atoms, basis, added))
    env = dict(os.environ, OPENLOWDIN_AIM_DIRECT="1", OPENLOWDIN_AIM_EXPORT_DIR=work)
    subprocess.run([lowdinbin, "-i", name + ".lowdin"], cwd=work, env=env, capture_output=True, text=True)
    text = readText(os.path.join(work, name + ".out"))
    record = readText(os.path.join(work, name + ".direct.aim.json"))
    return text, json.loads(record) if record else {}


def main():
    if configValue("OPENLOWDIN_ENABLE_AIM_DIRECT", "OFF") != "ON":
        print(test.str_yellow(" ... SKIPPED: built without OPENLOWDIN_ENABLE_AIM_DIRECT"))
        sys.exit(0)
    lowdinbin = sys.argv[1] if len(sys.argv) == 2 else test.getDefaultLowdinBin()
    failures = []
    with tempfile.TemporaryDirectory() as work:
        for name, atoms, basis, added in HELD:
            text, record = run(lowdinbin, work, name, atoms, basis, added)
            center, distance = NEAREST[name]
            nuclei = record.get("nuclei", [])
            if "[AIM-DIRECT] REFUSED (status -101)" not in text:
                failures.append(name + ": no refusal in the output")
            if "Atom H%d (center %d)" % (center, center) not in text or "bohr away" not in text:
                failures.append(name + ": the output does not name the atom and the distance")
            if record.get("status") != -101 or "basins" in record:
                failures.append(name + ": the record is not a refusal without basins")
            if len(nuclei) != 1 or nuclei[0].get("center") != center or \
                    abs(nuclei[0].get("nearest_maximum_distance_bohr", -1.0) - distance) > 1.0e-4:
                failures.append(name + ": wrong nucleus or distance %s" % nuclei)
        for name, atoms, basis, added in DOUBLE:
            text, record = run(lowdinbin, work, name, atoms, basis, added)
            basins = record.get("basins", [])
            if "REFUSED" in text or record.get("status") != 0 or len(basins) != 2:
                failures.append(name + ": no two basins")
                continue
            for basin in basins:
                symbol = "F" if abs(basin["attractor_xyz"][2]) < 0.5 else "H"
                if basin["converged"] != 1 or abs(basin["Gamma_N"] - GAMMA_N[symbol]) > 1.0e-6:
                    failures.append(name + ": basin of %s is %.10f" % (symbol, basin["Gamma_N"]))
    for failure in failures:
        print(failure)
    if failures:
        print(test.str_red(" ... NOT OK"))
        sys.exit(1)
    print(test.str_green(" ... OK"))
    sys.exit(0)


main()
