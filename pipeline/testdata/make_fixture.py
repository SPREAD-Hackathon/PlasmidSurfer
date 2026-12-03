#!/usr/bin/env python3
"""
Build a small synthetic input set with the same schemas as the real pipeline
inputs, so `score_klebsiella.py`, `export_graph.py` and `build_web_extras.py`
can be run end to end without the PLSDB and PLING downloads.

WHY THIS EXISTS
---------------
The real inputs are not in the repository and are large: the PLING distance
file alone is ~420 MB (`pipeline/README.md`). So there was no way to run the
pipeline, which is how two modules went missing without anyone noticing. This
fixture is ~90 plasmids and runs in seconds, which makes the pipeline testable
on every change.

IT IS A WIRING TEST, NOT A SCIENCE TEST. The gene symbols, countries and
ecosystem tags are drawn from the real vocabulary so the parsers and the tier
ladder get properly exercised, but the plasmids are invented and the numbers
they produce mean nothing biologically. What it proves is that every step runs,
that the schemas line up, and that the outputs have the shape the website
expects.

What it deliberately exercises:
  * every AMR tier, including 2+ carbapenemases and no-AMR
  * every MOB-suite mobility call, with and without machinery
  * hub plasmids, which PLING withholds from the typing table
  * a lineage that fires the potential-wave flag
  * sub-kilobase plasmids, which --min-length must drop
  * a non-Klebsiella plasmid, which --require-species must catch
  * missing countries, missing years and unmapped ecosystem tags

Usage
-----
    python testdata/make_fixture.py --out-dir /tmp/fixture
"""

from __future__ import annotations

import argparse
import random
from pathlib import Path

import pandas as pd

RNG = random.Random(20261203)

# --------------------------------------------------------------------------
# Vocabulary, all taken from the real shipped data
# --------------------------------------------------------------------------
GENES = {
    "multi_carb":   ["blaKPC-2", "blaNDM-1", "qnrS1"],
    "metallo":      ["blaNDM-5", "blaCTX-M-15", "blaTEM-1", "sul1"],
    "kpc":          ["blaKPC-2", "blaTEM-1"],
    "oxa48":        ["blaOXA-48", "blaOXA-1", "blaTEM-1", "qnrB1"],
    "ges":          ["blaGES-5", "aac(6')-Ib'"],
    "mcr":          ["mcr-1.1", "mph(A)", "mrx(A)"],
    "esbl":         ["blaCTX-M-15", "blaSHV-12", "aac(6')-Ib-cr5"],
    "ampc":         ["blaDHA-1", "armA", "qnrB4", "sul1"],
    "quinolone":    ["qnrS1", "blaLAP-2", "dfrA14", "tet(A)"],
    "narrow_bl":    ["blaTEM-1", "blaOXA-9", "aadA1"],
    "other_amr":    ["sul2", "tet(A)", "dfrA14", "aph(3')-Ia"],
    "none":         [],
}

STRESS_GENES = ["merA", "arsB", "qacE", "pcoA"]
VIRULENCE_GENES = ["iutA", "iucA", "rmpA"]

COUNTRIES = ["USA", "China", "China,Chengdu,Sichuan", "United Kingdom",
             "Germany", "Spain", "India", "Brazil", "USA,VA", "Japan",
             "37.09N;121E", ""]

ECOSYSTEM = [
    "host_associated,blood", "host_associated,sputum", "fecal",
    "wastewater,sewage", "soil,terrestrial", "food,meat",
    "host_associated,urinary_system", "laboratory", "cell_culture", "",
]

MOBILITY = ["conjugative", "mobilizable", "non-mobilizable", ""]

REPLICONS = ["IncFIB", "IncFIB,IncHI1B", "IncR", "IncX3", "IncQ1",
             "ColRNAI_rep_cluster_1987", "rep_cluster_2350"]


def build() -> dict[str, pd.DataFrame]:
    rows_typing, rows_nuccore, rows_tax, rows_bio = [], [], [], []
    rows_pling, rows_amr = [], []
    hubs: list[str] = []
    ids: list[str] = []

    def add(acc, *, cargo, mobility, machinery, lineage, size=60000,
            species="Klebsiella pneumoniae", hub=False, country=None,
            ecosystem=None, year="2023-04-11"):
        """One plasmid, written into every input table at once."""
        uid = len(rows_nuccore) + 1000
        rows_typing.append({
            "NUCCORE_ACC": acc,
            "size": size,
            "gc": round(RNG.uniform(0.45, 0.58), 3),
            "num_contigs": 1,
            "rep_type(s)": RNG.choice(REPLICONS),
            # Machinery columns are what the mobility bonuses read.
            "relaxase_type(s)": "MOBF" if "relaxase" in machinery else "-",
            "mpf_type": "MPF_T" if "mpf" in machinery else "-",
            "orit_type(s)": "oriT_rep1" if "orit" in machinery else "-",
            "predicted_mobility": mobility,
            "primary_cluster_id": f"AB{lineage or 0}",
        })
        rows_nuccore.append({
            "NUCCORE_ACC": acc, "NUCCORE_UID": uid,
            "TAXONOMY_UID": uid, "BIOSAMPLE_UID": uid,
            "NUCCORE_CreateDate": year, "NUCCORE_Length": size,
            "NUCCORE_Topology": "circular", "NUCCORE_Completeness": "complete",
        })
        rows_tax.append({
            "TAXONOMY_UID": uid, "TAXONOMY_genus": species.split()[0],
            "TAXONOMY_species": species, "TAXONOMY_family": "Enterobacteriaceae",
            "TAXONOMY_order": "Enterobacterales",
            "TAXONOMY_phylum": "Pseudomonadota",
        })
        rows_bio.append({
            "BIOSAMPLE_UID": uid, "BIOSAMPLE_ACC": f"SAMN{uid:08d}",
            "ECOSYSTEM_tags": (ecosystem if ecosystem is not None
                               else RNG.choice(ECOSYSTEM)),
            "DISEASE_group": "", "LOCATION_name": (country if country is not None
                                                   else RNG.choice(COUNTRIES)),
        })
        ids.append(acc)

        # PLING withholds hub plasmids from the typing table: a hub bridges
        # many communities and so belongs to none. score_klebsiella.py turns
        # each into its own singleton, which is why hubs score as they do.
        if hub:
            hubs.append(acc)
        elif lineage is not None:
            rows_pling.append({
                "plasmid": acc,
                "type": f"community_0_subcommunity_{7000 + lineage}",
            })

        for g in GENES[cargo]:
            rows_amr.append({"plasmid": acc, "Element symbol": g, "Type": "AMR"})
        # Stress and virulence rows must be present: score_klebsiella.py filters
        # on Type == AMR, and if that filter ever breaks, metal and virulence
        # genes would silently enter the resistance ladder.
        if RNG.random() < 0.4:
            rows_amr.append({"plasmid": acc,
                             "Element symbol": RNG.choice(STRESS_GENES),
                             "Type": "STRESS"})
        if RNG.random() < 0.25:
            rows_amr.append({"plasmid": acc,
                             "Element symbol": RNG.choice(VIRULENCE_GENES),
                             "Type": "VIRULENCE"})

    # ---- lineage 1: the potential-wave case -----------------------------
    # Loaded relatives, plus clean conjugative members that should flag.
    for i in range(6):
        add(f"FX_WAVE_CARB_{i}.1", cargo="metallo", mobility="conjugative",
            machinery=["relaxase", "mpf"], lineage=1, country="China")
    for i in range(8):
        add(f"FX_WAVE_CLEAN_{i}.1", cargo="none", mobility="conjugative",
            machinery=["relaxase", "mpf", "orit"], lineage=1,
            country=RNG.choice(["USA", "Germany", "India", "Brazil"]))
    for i in range(3):
        add(f"FX_WAVE_LOW_{i}.1", cargo="other_amr", mobility="mobilizable",
            machinery=[], lineage=1, country="Spain")

    # ---- lineage 2: a big, widely sampled lineage ------------------------
    for i in range(20):
        add(f"FX_BIG_{i}.1", cargo=RNG.choice(
            ["kpc", "esbl", "oxa48", "narrow_bl", "other_amr", "none"]),
            mobility=RNG.choice(["conjugative", "mobilizable"]),
            machinery=RNG.choice([[], ["relaxase"], ["relaxase", "mpf"]]),
            lineage=2)

    # ---- lineage 3: every remaining AMR tier -----------------------------
    for i, cargo in enumerate(["multi_carb", "ges", "mcr", "ampc",
                               "quinolone", "metallo", "kpc", "oxa48"]):
        add(f"FX_TIER_{cargo}_{i}.1", cargo=cargo,
            mobility="conjugative", machinery=["relaxase"], lineage=3,
            country="USA", ecosystem="host_associated,blood")

    # ---- lineage 4: non-mobilisable, narrow -----------------------------
    for i in range(5):
        add(f"FX_STATIC_{i}.1", cargo="narrow_bl", mobility="non-mobilizable",
            machinery=[], lineage=4, country="Japan")

    # ---- lineage 5: missing metadata throughout --------------------------
    for i in range(4):
        add(f"FX_NOMETA_{i}.1", cargo="other_amr", mobility="",
            machinery=[], lineage=5, country="", ecosystem="", year="")

    # ---- singletons ------------------------------------------------------
    for i in range(10):
        add(f"FX_SOLO_{i}.1", cargo=RNG.choice(["none", "other_amr", "esbl"]),
            mobility=RNG.choice(MOBILITY), machinery=[],
            lineage=100 + i)

    # ---- hub plasmids: withheld from the PLING typing table --------------
    for i in range(6):
        add(f"FX_HUB_{i}.1", cargo=RNG.choice(["kpc", "none", "esbl"]),
            mobility="conjugative", machinery=["relaxase"], lineage=None,
            hub=True)

    # ---- edge cases ------------------------------------------------------
    # Dropped by --min-length 1000.
    add("FX_TINY_0.1", cargo="none", mobility="", machinery=[], lineage=6,
        size=740)
    add("FX_TINY_1.1", cargo="other_amr", mobility="", machinery=[],
        lineage=6, size=312)
    # Caught by --require-species "Klebsiella pneumoniae". Left OUT of the ids
    # list below so the normal run passes; see run_smoke_test.sh, which runs a
    # second pass that includes it and expects a non-zero exit.
    add("FX_WRONGSP_0.1", cargo="esbl", mobility="conjugative",
        machinery=["relaxase"], lineage=2, species="Escherichia coli")

    # ---- PLING pairwise distances ----------------------------------------
    # Only within-lineage pairs, which is what PLING produces: plasmids in
    # different subcommunities are far apart by construction.
    by_lineage: dict[str, list[str]] = {}
    for r in rows_pling:
        by_lineage.setdefault(r["type"], []).append(r["plasmid"])
    dist = []
    for members in by_lineage.values():
        for i, a in enumerate(members):
            for b in members[i + 1:]:
                dist.append({"plasmid_1": a, "plasmid_2": b,
                             "distance": RNG.randint(1, 8)})

    return {
        "typing.csv": pd.DataFrame(rows_typing),
        "nuccore.csv": pd.DataFrame(rows_nuccore),
        "taxonomy.csv": pd.DataFrame(rows_tax),
        "biosample.csv": pd.DataFrame(rows_bio),
        "typing.tsv": pd.DataFrame(rows_pling),
        "hub_plasmids.csv": pd.DataFrame({"hub_plasmids": hubs}),
        "all_plasmids_distances.tsv": pd.DataFrame(dist),
        "kp_plasmid_ids.tsv": pd.DataFrame(
            {"plasmid": [a for a in ids if not a.startswith("FX_WRONGSP")]}),
        "_amr_rows": pd.DataFrame(rows_amr),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    a = ap.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)

    tables = build()
    amr = tables.pop("_amr_rows")

    for name, df in tables.items():
        sep = "\t" if name.endswith((".tsv", ".txt")) else ","
        df.to_csv(a.out_dir / name, sep=sep, index=False)
        print(f"  {name:<32} {len(df):>6,} rows")

    # The AMR input is an Excel workbook whose sheet name the pipeline looks
    # for by name, so this has to be a real .xlsx, not a CSV.
    xlsx = a.out_dir / "Pling_AMR_Kleborate_Master_10116.xlsx"
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        amr.to_excel(xw, sheet_name="Raw_AMRFinder", index=False)
    print(f"  {xlsx.name:<32} {len(amr):>6,} rows "
          f"(sheet 'Raw_AMRFinder')")

    n = len(tables["typing.csv"])
    print(f"\nFixture written to {a.out_dir}  ({n} plasmids, "
          f"{len(tables['hub_plasmids.csv'])} hubs)")


if __name__ == "__main__":
    main()
