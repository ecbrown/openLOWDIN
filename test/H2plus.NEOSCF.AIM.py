#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""AIM export of NEO-UHF H2+: quantum protons are species of the operator, never point charges."""

import sys

import lowdinTestFunctions as test
import aimExportFunctions as aim


def references():
    refs = {"NEO-HF energy": [-0.512813250108, 1E-8],
            "reference centres": [2.0, 0.0],
            "classical charges": [0.0, 0.0],
            "net charge": [1.0, 1E-12],
            "quantum species": [2.0, 0.0],
            "kinetic_s2 minus native": [0.0, 1E-11],
            "kinetic_s3 minus native": [0.0, 1E-11],
            "coulomb_s1_s2 minus native": [0.0, 1E-11],
            "coulomb_s1_s3 minus native": [0.0, 1E-11],
            "coulomb_s2_s3 minus native": [0.0, 1E-11],
            "one_electron minus native": [0.0, 1E-11],
            "two_electron magnitude": [0.0, 1E-11],
            "product-ansatz pair tensors": [3.0, 0.0],
            "rank-3 coverage not UNAVAILABLE": [0.0, 0.0],
            "nuclear treatment is NON_BORN_OPPENHEIMER": [1.0, 0.0]}
    refs.update(aim.commonReferences())
    return refs


def readValues(values, name):
    values["NEO-HF energy"] = test.getSCFTotalEnergy(name)
    values.update(aim.commonValues(name))
    text = aim.readText(aim.exportPath(name))
    terms = (aim.manifest(text) or (None, None, {}))[2]
    native = aim.nativeComponents(name + ".out")
    kinetic = {n[0]: v for n, v in native["kinetic"]}
    hartree = {frozenset(n): v for n, v in native["hartree"]}
    values["kinetic_s2 minus native"] = terms.get("kinetic_s2", aim.BIG) - kinetic["H-A_1"]
    values["kinetic_s3 minus native"] = terms.get("kinetic_s3", aim.BIG) - kinetic["H-B_1"]
    values["coulomb_s1_s2 minus native"] = terms.get("coulomb_s1_s2", aim.BIG) - hartree[frozenset(("E-ALPHA", "H-A_1"))]
    values["coulomb_s1_s3 minus native"] = terms.get("coulomb_s1_s3", aim.BIG) - hartree[frozenset(("E-ALPHA", "H-B_1"))]
    values["coulomb_s2_s3 minus native"] = terms.get("coulomb_s2_s3", aim.BIG) - hartree[frozenset(("H-A_1", "H-B_1"))]
    audited = aim.nativeAuditedTerms(name + ".out")
    values["one_electron minus native"] = terms.get("one_electron", aim.BIG) - audited["one_electron"]
    values["two_electron magnitude"] = abs(terms.get("two_electron", 0.0))
    values["reference centres"] = float(len(aim.referenceCentres(text)))
    charges = aim.nuclearCharges(text)
    centres = {row[0] for row in aim.referenceCentres(text)}
    values["classical charges"] = sum(z for i, z in enumerate(charges, start=1) if i not in centres)
    values["net charge"] = aim.scalarReal(text, "Net Charge", aim.BIG)
    values["quantum species"] = float(len([r for r in aim.operatorSpecies(text) if r["AIM Species Kind"] == "QUANTUM_NUCLEUS"]))
    values["nuclear treatment is NON_BORN_OPPENHEIMER"] = \
        1.0 if aim.scalarText(text, "AIM Operator Nuclear Treatment") == "NON_BORN_OPPENHEIMER" else 0.0
    coverage = aim.coverageRecords(text)
    values["product-ansatz pair tensors"] = float(len([c for c in coverage if c["kind"] == "PRODUCT_ANSATZ"
                                                       and c["status"] == "APPROXIMATE" and c["rank"] == 2]))
    values["rank-3 coverage not UNAVAILABLE"] = float(len([c for c in coverage if c["rank"] == 3
                                                           and c["status"] != "UNAVAILABLE"]))


if __name__ == "__main__":
    testName = sys.argv[0][:-3]
    aim.setExportEnvironment(testName)
    test.performTest(testName, references, readValues)
