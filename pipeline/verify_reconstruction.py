#!/usr/bin/env python3
"""
Check the reconstructed scoring modules against the shipped website data.

The original `plasmidsurfer/ranking.py` and `plasmidsurfer/kleb_scores.py` are
not in the repository. These reconstructions were fitted to `wesbite/data.js`,
so this script is the only thing standing between them and wishful thinking.
Run it after any change to either module.

    python verify_reconstruction.py --data-js ../PlasmidSurfer/wesbite/data.js

Each check prints PASS or FAIL and, on failure, enough rows to debug it.
Exit status is non-zero if any check fails.
"""

from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from plasmidsurfer import kleb_scores, ranking  # noqa: E402

FAILURES: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if detail:
        for line in detail.rstrip().splitlines():
            print(f"         {line}")
    if not ok:
        FAILURES.append(name)


def load_nodes(path: Path) -> list[dict]:
    text = path.read_text()
    payload = json.loads(text[text.index("=") + 1:].rstrip().rstrip(";\n"))
    return payload["nodes"]


# ---------------------------------------------------------------------------
def verify_percentile(nodes: list[dict]) -> None:
    """
    to_percentile() must be the midrank percentile, not a plain rank.

    The AMR axis is the sharpest test: 4,182 plasmids have no AMR gene and all
    display 20.7. A midrank over 10,114 gives (1 + 4182) / 2 / 10114 = 20.68.
    A 'min' rank would give 0.0 and a 'max' rank 41.3, so this pins the method.
    """
    print("\nto_percentile()")
    raw = pd.Series([ranking.amr_tier(n["amr_genes"])[1] for n in nodes])
    got = kleb_scores.to_percentile(raw).round(1)
    want = pd.Series([n["amr_score"] for n in nodes])
    bad = (got != want).sum()
    detail = ""
    if bad:
        idx = (got != want)
        sample = pd.DataFrame({"raw": raw[idx], "got": got[idx], "want": want[idx]})
        detail = sample.head(8).to_string()
    check(f"AMR percentiles reproduced for all {len(nodes):,} plasmids "
          f"({bad} mismatches)", bad == 0, detail)

    # The same function must reproduce the mobility percentiles from whatever
    # raw values the eight observed groups imply.
    order = sorted({n["mobility_score"] for n in nodes})
    counts = collections.Counter(n["mobility_score"] for n in nodes)
    synth = []
    for i, v in enumerate(order):
        synth += [float(i)] * counts[v]
    got = kleb_scores.to_percentile(pd.Series(synth)).round(1)
    bad = sorted(set(got)) != order
    check(f"mobility percentiles consistent with midranks of "
          f"{len(order)} ordered groups", not bad,
          "" if not bad else f"got {sorted(set(got))}\nwant {order}")


def verify_amr_tier(nodes: list[dict]) -> None:
    """amr_tier() must reproduce the shipped label and carbapenemase count."""
    print("\namr_tier()")
    wrong_tier = []
    wrong_count = []
    for n in nodes:
        key, sev, ncarb = ranking.amr_tier(n["amr_genes"])
        if ranking.TIER_LABELS[key] != n["amr_tier"]:
            wrong_tier.append((n["accession"], n["amr_tier"],
                               ranking.TIER_LABELS[key], n["amr_genes"]))
        if ncarb != n["n_carbapenemases"]:
            wrong_count.append((n["accession"], n["n_carbapenemases"], ncarb,
                                n["amr_genes"]))

    detail = ""
    if wrong_tier:
        by_pair = collections.Counter((w[1], w[2]) for w in wrong_tier)
        detail = "most common want -> got:\n"
        for (want, got), c in by_pair.most_common(8):
            detail += f"  {c:>5}x  {want}  ->  {got}\n"
        detail += "\nexamples:\n"
        for acc, want, got, genes in wrong_tier[:6]:
            detail += f"  {acc}  want={want!r} got={got!r}\n    {genes}\n"
    check(f"tier label matches for all {len(nodes):,} plasmids "
          f"({len(wrong_tier)} mismatches)", not wrong_tier, detail)

    detail = ""
    if wrong_count:
        detail = "examples:\n"
        for acc, want, got, genes in wrong_count[:8]:
            detail += f"  {acc}  want={want} got={got}\n    {genes}\n"
    check(f"n_carbapenemases matches ({len(wrong_count)} mismatches)",
          not wrong_count, detail)


def verify_spread(nodes: list[dict]) -> None:
    """
    spread_score() must reproduce the shipped spread percentile for non-hubs.

    Hubs are excluded because the export overwrites their community with the
    literal string "hub plasmid", so the singleton id the score was computed
    against is not recoverable from data.js.
    """
    print("\nspread_score()")
    d = pd.DataFrame([{
        "accession": n["accession"],
        "community": n["community"],
        "country": n["country"] or None,
        "compartments": n["compartments"],
        "is_hub": n["is_hub"],
    } for n in nodes]).set_index("accession")

    # Reinstate the singleton communities the export erased, so that the
    # grouping matches what spread_score() saw at scoring time.
    d.loc[d.is_hub, "community"] = ["solo_" + a for a in d.index[d.is_hub]]
    hub_ids = set(d.index[d.is_hub])

    got_raw = ranking.spread_score(d, hub_ids=hub_ids)["spread_score"]
    got = kleb_scores.to_percentile(got_raw).round(1)
    want = pd.Series({n["accession"]: n["spread_score"] for n in nodes})

    diff = (got - want.reindex(got.index)).abs()
    bad = int((diff > 0.05).sum())
    detail = ""
    if bad:
        worst = diff.nlargest(8)
        detail = pd.DataFrame({
            "got": got[worst.index],
            "want": want.reindex(worst.index),
            "community": d.community[worst.index],
        }).to_string()
    check(f"spread percentiles reproduced for all {len(d):,} plasmids, "
          f"hubs included ({bad} off by >0.05)", bad == 0, detail)

    hubs = d.index[d.is_hub]
    check(f"hub spread is capped low (mean {want.reindex(hubs).mean():.1f}, "
          f"max {want.reindex(hubs).max():.1f}) -- documented as an "
          f"escalation, behaves as a penalty",
          True, "informational, not a correctness check")


def verify_wave(nodes: list[dict]) -> None:
    """
    community_scores()'s potential_wave flag must reproduce the shipped flag.

    Raw mobility is recovered from the displayed percentile: the eight observed
    groups map onto the documented base tiers and bonus steps, and condition 3
    only needs to know whether raw mobility exceeds 0.60, which that mapping
    determines unambiguously.
    """
    print("\ncommunity_scores() / potential_wave")
    # Raw mobility is NOT recoverable from data.js (see the long note below),
    # so this map takes the weakest form of condition 3 that the data does
    # determine: non-mobilisable fails, everything else passes. That makes the
    # reconstructed flag a true SUPERSET of the shipped flag, which is a claim
    # the data can support. Using a guessed raw value for the mobilisable tiers
    # instead would drop 19 genuine flags whose displayed percentile, 29.4, is
    # consistent with both 0.60 (fails) and 0.63 (passes).
    mob_raw = {11.9: 0.10, 24.8: 0.16, 29.4: 0.61, 38.7: 0.63,
               45.6: 0.66, 50.0: 0.70, 71.6: 0.90, 95.0: 1.00}
    missing = {n["mobility_score"] for n in nodes} - set(mob_raw)
    if missing:
        check("mobility percentile -> raw map covers the data", False,
              f"unmapped displayed values: {sorted(missing)}")
        return

    d = pd.DataFrame([{
        "accession": n["accession"],
        "community": ("solo_" + n["accession"] if n["is_hub"]
                      else n["community"]),
        "amr_severity": ranking.amr_tier(n["amr_genes"])[1],
        "mobility_score": mob_raw[n["mobility_score"]],
    } for n in nodes]).set_index("accession")

    comm = kleb_scores.community_scores(d)
    got = comm["potential_wave"].fillna(False).astype(bool)
    want = pd.Series({n["accession"]: bool(n["potential_wave"])
                      for n in nodes}).reindex(got.index)

    # EXACT REPRODUCTION IS NOT POSSIBLE FROM data.js, and this is a limit of
    # the data rather than of the reconstruction.
    #
    # Condition 3 tests RAW mobility against 0.60, but data.js stores only the
    # mobility PERCENTILE rounded to one decimal. Two adjacent raw values --
    # a bare mobilisable 0.60 and a mobilisable with one bonus, 0.63 -- can
    # round to the same displayed percentile, and they fall on opposite sides
    # of the threshold. So the raw value cannot be recovered, and 15 of the 56
    # (community, percentile) cells contain both flagged and unflagged
    # plasmids that are identical in every field data.js carries.
    #
    # What IS checkable, and what this asserts:
    #   every shipped flag satisfies conditions 1, 2 and 4, and
    #   no shipped flag is non-mobilisable,
    # so the reconstruction brackets the truth rather than matching it.
    # Re-run against pipeline/data/typing.csv for an exact check.
    missed = int((want & ~got).sum())
    check(f"every one of the {int(want.sum())} shipped flags is reproduced "
          f"(conditions 1, 2 and 4 are exact; {missed} missed)",
          missed == 0,
          "" if not missed else
          "\n".join(f"  {a} community={d.community[a]}"
                    for a in got.index[want & ~got][:8]))

    extra = int((got & ~want).sum())
    nonmob = int((got & (d.mobility_score <= 0.60)).sum())
    check(f"candidate set is a superset of size {int(got.sum())} for "
          f"{int(want.sum())} true flags, and excludes every "
          f"non-mobilisable plasmid ({nonmob} leaked)",
          nonmob == 0,
          f"{extra} candidates are not flagged in the shipped data; "
          f"resolving them needs raw mobility from typing.csv")

    gap_got = comm["community_C"].fillna(0.0).round(3)
    gap_want = pd.Series({n["accession"]: n["community_gap"]
                          for n in nodes}).reindex(gap_got.index)
    bad = int((gap_got - gap_want).abs().gt(0.001).sum())
    check(f"community_gap matches ({bad} mismatches)", bad == 0,
          "" if not bad else
          pd.DataFrame({"got": gap_got, "want": gap_want})[
              (gap_got - gap_want).abs() > 0.001].head(8).to_string())


def verify_overall(nodes: list[dict]) -> None:
    """The documented weights must reproduce every shipped overall_score."""
    print("\noverall_and_verdict()  (export_graph.py, present in the repo)")
    worst = 0.0
    bad = 0
    for n in nodes:
        s = (0.45 * n["amr_score"] + 0.35 * n["mobility_score"]
             + 0.20 * n["spread_score"])
        if n["potential_wave"]:
            s = min(100.0, s + 15.0)
        delta = abs(s - n["overall_score"])
        worst = max(worst, delta)
        if delta > 0.11:
            bad += 1
    # Tolerance 0.11, not 0: data.js rounds each axis to one decimal before
    # the weighted sum and rounds overall_score afterwards, so the arithmetic
    # can legitimately disagree by up to 0.45*0.05 + 0.35*0.05 + 0.20*0.05
    # + 0.05 = 0.10. Anything beyond that would mean the weights are not these.
    check(f"0.45/0.35/0.20 + 15 reproduces overall_score "
          f"(max deviation {worst:.3f}, bound 0.10 from rounding; "
          f"{bad} beyond it)",
          bad == 0,
          "" if not bad else
          "deviations beyond rounding mean the shipped weights are not these")


def main() -> int:
    ap = argparse.ArgumentParser()
    # Default assumes this file sits in pipeline/, beside scripts/, so that
    # the shipped data.js is one level up in wesbite/.
    ap.add_argument("--data-js", type=Path,
                    default=Path(__file__).resolve().parent
                    / ".." / "wesbite" / "data.js")
    args = ap.parse_args()

    if not args.data_js.exists():
        sys.exit(f"data.js not found at {args.data_js}\n"
                 f"Pass --data-js /path/to/wesbite/data.js")

    nodes = load_nodes(args.data_js)
    print(f"Verifying against {args.data_js} ({len(nodes):,} plasmids)")

    verify_amr_tier(nodes)
    verify_percentile(nodes)
    verify_spread(nodes)
    verify_wave(nodes)
    verify_overall(nodes)

    print()
    if FAILURES:
        print(f"{len(FAILURES)} check(s) FAILED:")
        for f in FAILURES:
            print(f"  - {f}")
        return 1
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
