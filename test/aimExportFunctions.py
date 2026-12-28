#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
# Part of openLOWDIN; distributed under the GNU General Public License, version 3 (see LICENSE).
"""Helpers of the AIM export tests (proposed layout AIM-MC-EXPORT-1).

A test sets OPENLOWDIN_AIM_EXPORT_DIR, runs the deck through lowdinTestFunctions.performTest
and compares quantities read back from the exported .in.wfx (and its .in.aimh5 twin) with the
native output. Only the standard library is used.
"""
import os
import re
import sys

TEXT_CAP = 127          # AIM_WFX_STATE_TEXT_CAP - 1 bytes of every state identity text


def setExportEnvironment(testName, scfReference=False):
    """Direct the export of the test run to <testName>.aimexport and return that directory."""
    directory = os.path.abspath(testName + ".aimexport")
    os.makedirs(directory, exist_ok=True)
    for name in os.listdir(directory):
        os.remove(os.path.join(directory, name))
    os.environ["OPENLOWDIN_AIM_EXPORT_DIR"] = directory
    if scfReference:
        os.environ["OPENLOWDIN_AIM_EXPORT_SCF_REFERENCE"] = "1"
    else:
        os.environ.pop("OPENLOWDIN_AIM_EXPORT_SCF_REFERENCE", None)
    return directory


def exportPath(testName, suffix=".in.wfx"):
    return os.path.join(os.path.abspath(testName + ".aimexport"), testName + suffix)


def readText(path):
    if not os.path.isfile(path):
        return ""
    with open(path, "r") as handle:
        return handle.read()


def blocks(text, tag):
    """Bodies of every <tag> ... </tag> block (non-nested use of the same tag)."""
    pattern = re.compile("<" + re.escape(tag) + r">\n(.*?)\n</" + re.escape(tag) + ">", re.S)
    return [match.group(1) for match in pattern.finditer(text)]


def scalarText(text, tag, default=None):
    found = blocks(text, tag)
    return found[0].strip() if found else default


def scalarReal(text, tag, default=None):
    value = scalarText(text, tag)
    return float(value) if value not in (None, "") else default


def manifest(text):
    """<AIM Native Energy Terms> as (state, identity, {name: value}); None when absent."""
    found = blocks(text, "AIM Native Energy Terms")
    if not found:
        return None
    state, identity, terms = "", "", {}
    for line in found[0].splitlines():
        words = line.split(None, 1)
        if not words:
            continue
        if words[0] == "STATE":
            state = words[1].strip() if len(words) > 1 else ""
        elif words[0] == "IDENTITY":
            identity = words[1].strip() if len(words) > 1 else ""
        else:
            terms[words[0]] = float(words[1])
    return state, identity, terms


def components(text):
    """<AIM Multicomponent Energy Components> as a list of (class, species A, species B, value)."""
    found = blocks(text, "AIM Multicomponent Energy Components")
    rows = []
    if not found:
        return rows
    for line in found[0].splitlines():
        words = line.split()
        if len(words) == 4 and words[0] not in ("STATE", "IDENTITY"):
            rows.append((words[0], words[1], words[2], float(words[3])))
    return rows


def operatorSpecies(text):
    """Rows of the operator species table as dictionaries of tag -> text."""
    rows = []
    for body in blocks(text, "AIM Operator Species"):
        row = {}
        for tag in ("AIM Species Index", "AIM Species Symbol", "AIM Species Kind", "AIM Species Mass Me",
                    "AIM Species Charge", "AIM Species Spin", "AIM Species Statistics",
                    "AIM Species Particle Count", "AIM Species Spin Sector"):
            row[tag] = scalarText(body, tag)
        centres = blocks(body, "AIM Species Reference Centers")
        row["centres"] = [int(word) for word in centres[0].split()] if centres else []
        rows.append(row)
    return rows


def referenceCentres(text):
    """Rows (centre, species, particle) of <AIM Quantum Reference Centers>."""
    found = blocks(text, "AIM Quantum Reference Centers")
    rows = []
    if found:
        for line in found[0].splitlines():
            words = line.split()
            if len(words) == 3 and words[0].isdigit():
                rows.append(tuple(int(word) for word in words))
    return rows


def nuclearCharges(text):
    found = blocks(text, "Nuclear Charges")
    return [float(word) for word in found[0].split()] if found else []


def coverageRecords(text):
    """Coverage records as dictionaries: state, rank, legs, kind, status, reason."""
    rows = []
    for body in blocks(text, "AIM RDM Coverage Record"):
        legs = re.findall(r"<AIM RDM Species Leg>\n\s*(.*?)\n</AIM RDM Species Leg>", body, re.S)
        rows.append({
            "state": int(scalarText(body, "AIM State ID")),
            "rank": int(scalarText(body, "AIM RDM Rank")),
            "legs": [leg.strip() for leg in legs],
            "kind": scalarText(body, "AIM Density Kind"),
            "status": scalarText(body, "AIM RDM Coverage Status"),
            "reason": scalarText(body, "AIM RDM Coverage Reason", ""),
        })
    return rows


def tensorRecords(text):
    """Tensor blocks as dictionaries with trace data (values are not parsed)."""
    rows = []
    for body in blocks(text, "AIM RDM Tensor Block"):
        legs = re.findall(r"<AIM RDM Species Axis>\n\s*(.*?)\n</AIM RDM Species Axis>", body, re.S)
        rows.append({
            "rank": int(scalarText(body, "AIM RDM Rank")),
            "legs": [leg.strip() for leg in legs],
            "kind": scalarText(body, "AIM RDM Density Kind"),
            "scope": scalarText(body, "AIM RDM Basis Scope"),
            "trace": float(scalarText(body, "AIM RDM Trace").split()[0]),
            "expected": float(scalarText(body, "AIM RDM Expected Trace").split()[0]),
        })
    return rows


def identityTexts(text):
    """Every text of the state identity records (each must fit AIM's 128-byte field)."""
    texts = []
    for body in blocks(text, "AIM State Identity Record"):
        for tag in ("AIM Producer", "AIM Method", "AIM State Symmetry", "AIM State Spin Sector",
                    "AIM State Label", "AIM Ensemble Label", "AIM State Data Status"):
            value = scalarText(body, tag)
            if value is not None:
                texts.append(value)
    return texts


def nativeComponents(outputPath):
    """Printed native energy components of an SCF run, in hartree.

    Returns a dictionary with the keys 'classical', 'total' and lists of (species..., value) tuples under
    'kinetic', 'fixed', 'hartree' and 'exchange'. Electronic species are those whose name starts with 'E-'.
    """
    result = {"classical": 0.0, "total": None, "kinetic": [], "fixed": [], "hartree": [], "exchange": []}
    patterns = [
        ("kinetic", re.compile(r"^\s*(\S+) Kinetic energy =\s*(-?\d+\.\d+)")),
        ("fixed", re.compile(r"^\s*(\S+)/Fixed interact\. energy =\s*(-?\d+\.\d+)")),
        ("hartree", re.compile(r"^\s*(\S+)/(\S+) Hartree energy =\s*(-?\d+\.\d+)")),
        ("exchange", re.compile(r"^\s*(\S+) Exchange energy =\s*(-?\d+\.\d+)")),
    ]
    with open(outputPath, "r") as handle:
        for line in handle:
            if "Fixed potential energy" in line:
                result["classical"] = float(line.split("=")[1])
            elif "TOTAL ENERGY =" in line and result["total"] is None:
                result["total"] = float(line.split("=")[1])
            for key, pattern in patterns:
                match = pattern.match(line)
                if match:
                    groups = match.groups()
                    result[key].append((groups[:-1], float(groups[-1])))
    return result


def isElectronic(name):
    return name.upper().startswith("E-")


def nativeAuditedTerms(outputPath):
    """Native nuclear_repulsion, one_electron and two_electron of a run, from the printed components."""
    native = nativeComponents(outputPath)
    oneElectron = sum(v for (n,), v in native["kinetic"] if isElectronic(n))
    oneElectron += sum(v for (n,), v in native["fixed"] if isElectronic(n))
    twoElectron = sum(v for (a, b), v in native["hartree"] if isElectronic(a) and isElectronic(b))
    twoElectron += sum(v for (n,), v in native["exchange"] if isElectronic(n))
    return {"nuclear_repulsion": native["classical"], "one_electron": oneElectron,
            "two_electron": twoElectron, "total": native["total"]}


def maxAbs(values):
    return max([abs(v) for v in values] + [0.0])


# ---------------------------------------------------------------------------------------------
# Checks every export test makes
# ---------------------------------------------------------------------------------------------
BIG = 1.0e9


def commonReferences():
    """Reference values (and tolerances) of the checks of commonValues: every one is a deviation from zero."""
    return {
        "export written": [1.0, 0.0],
        "manifest terms minus total": [0.0, 1.0e-10],
        "components minus total": [0.0, 1.0e-10],
        "energy tag minus manifest total": [0.0, 1.0e-12],
        "net charge minus expected": [0.0, 1.0e-12],
        "charge of the reference centres": [0.0, 0.0],
        "identity text bytes over 127": [0.0, 0.0],
        "coverage without tensor or tensor without coverage": [0.0, 0.0],
        "largest trace deviation": [0.0, 1.0e-8],
        "layout version present": [1.0, 0.0],
    }


def commonValues(testName):
    """Values of the common checks, read from <testName>.aimexport/<testName>.in.wfx."""
    text = readText(exportPath(testName))
    values = {key: BIG for key in commonReferences()}
    if not text:
        values["export written"] = 0.0
        return values
    values["export written"] = 1.0
    values["layout version present"] = 1.0 if scalarText(text, "AIM Operator Layout Version", "").startswith(
        "AIM-MC-EXPORT-1") else 0.0

    parsed = manifest(text)
    rows = components(text)
    if parsed is not None:
        state, identity, terms = parsed
        total = terms.get("total", BIG)
        values["manifest terms minus total"] = sum(v for k, v in terms.items() if k != "total") - total
        values["components minus total"] = sum(row[3] for row in rows) - total
        energy = scalarReal(text, "Energy = T + Vne + Vee + Vnn", BIG)
        values["energy tag minus manifest total"] = energy - total

    species = operatorSpecies(text)
    charges = nuclearCharges(text)
    centres = referenceCentres(text)
    refIndex = {row[0] for row in centres}
    fixed = sum(z for i, z in enumerate(charges, start=1) if i not in refIndex)
    quantum = sum(float(row["AIM Species Charge"]) * float(row["AIM Species Particle Count"])
                  for row in species if row["AIM Species Kind"] != "ELECTRON")
    electrons = sum(float(row["AIM Species Particle Count"]) for row in species if row["AIM Species Kind"] == "ELECTRON")
    declared = scalarReal(text, "Net Charge", BIG)
    values["net charge minus expected"] = declared - (fixed + quantum - electrons)
    values["charge of the reference centres"] = sum(charges[i - 1] for i in refIndex if i - 1 < len(charges))

    values["identity text bytes over 127"] = float(max([0] + [len(t.encode()) - 127 for t in identityTexts(text)]))

    coverage = coverageRecords(text)
    tensors = tensorRecords(text)
    keys = {(t["rank"], tuple(t["legs"][:t["rank"]]), t["kind"]) for t in tensors}
    wanted = {(c["rank"], tuple(c["legs"]), c["kind"]) for c in coverage if c["status"] in
              ("AVAILABLE", "ACTIVE_SPACE_ONLY", "APPROXIMATE")}
    values["coverage without tensor or tensor without coverage"] = float(len(keys ^ wanted))
    values["largest trace deviation"] = maxAbs([t["trace"] - t["expected"] for t in tensors])
    return values


def manifestValue(testName, name):
    parsed = manifest(readText(exportPath(testName)))
    if parsed is None:
        return BIG
    return parsed[2].get(name, 0.0)


# ---------------------------------------------------------------------------------------------
# Pair-data checks (spin-summed 1-RDM and 2-RDM over one orthonormal spatial set)
# ---------------------------------------------------------------------------------------------
def orbitalSetCheck(text):
    """Dictionary of the <AIM Operator Electron Orbital Set Check> lines."""
    found = blocks(text, "AIM Operator Electron Orbital Set Check")
    result = {}
    if found:
        for line in found[0].splitlines():
            words = line.split()
            if len(words) == 2:
                result[words[0]] = float(words[1])
    return result


def pairDataValues(text):
    """Deviations of the exported Extended MO set, 1-RDM and 2-RDM from the exact identities.

    Chemist order P2[p,q,r,s] = <a+_p a+_r a_s a_q>, row-major, p slowest; trace N(N-1), N = electrons.
    """
    values = {"extended MO count minus MO count": aim_big(), "1-RDM trace minus electrons": aim_big(),
              "2-RDM trace minus N(N-1)": aim_big(), "2-RDM contraction deviation": aim_big(),
              "2-RDM symmetry deviation": aim_big(), "Gram deviation": aim_big(),
              "projection residual": aim_big()}
    count = scalarText(text, "Extended MO Count")
    mos = scalarText(text, "Number of Occupied Molecular Orbitals")
    if count is None or mos is None:
        return values
    n = int(count)
    values["extended MO count minus MO count"] = float(n - int(mos))
    electrons = float(scalarText(text, "Number of Electrons"))
    rdm1 = blocks(text, "RDM Block")
    rdm2 = blocks(text, "2RDM Block")
    check = orbitalSetCheck(text)
    values["Gram deviation"] = check.get("gram_deviation", aim_big())
    values["projection residual"] = check.get("projection_residual", aim_big())
    if not rdm1 or not rdm2:
        return values
    d = [float(w) for w in rdm1[0].split()[2:]]
    p2 = [float(w) for w in rdm2[0].split()[1:]]
    if len(d) != n * n or len(p2) != n ** 4:
        return values
    values["1-RDM trace minus electrons"] = sum(d[i * n + i] for i in range(n)) - electrons
    trace = sum(p2[((p * n + p) * n + r) * n + r] for p in range(n) for r in range(n))
    values["2-RDM trace minus N(N-1)"] = trace - electrons * (electrons - 1.0)
    deviation = 0.0
    for p in range(n):
        for q in range(n):
            contracted = sum(p2[((p * n + q) * n + s) * n + s] for s in range(n))
            deviation = max(deviation, abs(contracted - (electrons - 1.0) * d[p * n + q]))
    values["2-RDM contraction deviation"] = deviation
    symmetry = 0.0
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s in range(n):
                    a = p2[((p * n + q) * n + r) * n + s]
                    symmetry = max(symmetry, abs(a - p2[((r * n + s) * n + p) * n + q]),
                                   abs(a - p2[((q * n + p) * n + s) * n + r]))
    values["2-RDM symmetry deviation"] = symmetry
    return values


def pairDataReferences(tolerance=1.0e-9):
    return {"extended MO count minus MO count": [0.0, 0.0], "1-RDM trace minus electrons": [0.0, tolerance],
            "2-RDM trace minus N(N-1)": [0.0, tolerance], "2-RDM contraction deviation": [0.0, tolerance],
            "2-RDM symmetry deviation": [0.0, tolerance], "Gram deviation": [0.0, 1.0e-8],
            "projection residual": [0.0, 1.0e-9]}


def aim_big():
    return BIG
