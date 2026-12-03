# Reconstructed PlasmidSurfer scoring modules

`pipeline/scripts/score_klebsiella.py` imports two modules that are not in the
PlasmidSurfer repository and never have been on any commit:

```python
from plasmidsurfer import grouping, kleb_scores, metadata as meta_mod
from plasmidsurfer import ranking
```

They hold the AMR tier ladder, the mobility scoring, the spread score, the
percentile conversion and the potential-wave conditions — that is, almost all
of the scoring. This directory reconstructs them.

## What is here

```
plasmidsurfer/ranking.py        AMR ladder, mobility scoring, spread score
plasmidsurfer/kleb_scores.py    percentiles, lineage scores, the wave flag
plasmidsurfer/grouping.py       PLING lineages, with the level= argument
plasmidsurfer/metadata.py       country/compartment/year cleaning  (copied)
plasmidsurfer/cargo.py          AMR gene parsing                   (copied)
verify_reconstruction.py        checks the scoring against wesbite/data.js
testdata/make_fixture.py        73-plasmid synthetic dataset
run_smoke_test.sh               runs all four pipeline steps on that fixture
scripts/score_klebsiella.py     patched (see "Two fixes in the scripts")
scripts/build_web_extras.py     patched (see "Two fixes in the scripts")
```

`metadata.py` and `cargo.py` are copied verbatim from `plasmid_surfer_risk/`;
only `grouping.py` needed a change, the `level=` argument that
`score_klebsiella.py:287` passes and the older copy does not accept.

## Running it end-to-end

The pipeline now runs start to finish. The real inputs are about 420 MB and are
not in the repository, so `testdata/make_fixture.py` builds a 73-plasmid
synthetic stand-in with the same column layout, including deliberately awkward
cases (a sub-kilobase fragment, a non-*pneumoniae* plasmid, hub plasmids,
plasmids designed to trip each AMR tier and the wave flag).

```bash
cd pipeline
./run_smoke_test.sh            # all four steps, temp dir, cleans up
./run_smoke_test.sh /tmp/fx    # keep the fixture and the outputs
```

It checks imports, runs `score_klebsiella.py`, `export_graph.py` and
`build_web_extras.py`, asserts the three generated `.js` files name the same
communities, and confirms `--require-species` actually rejects a wrong-species
plasmid. The generated `data.js` was loaded in the real `wesbite/index.html`:
the graph draws, the detail panel fills, and both "Show on map" and "Show
timeline" open with no console errors.

The smoke test proves the pipeline *runs*. It says nothing about whether the
numbers are right — that is what `verify_reconstruction.py` is for.

## Two fixes in the scripts

Both are in existing repository code, not in the reconstruction, and both were
found by running the pipeline rather than by reading it.

**`score_klebsiella.py` silently dropped plasmids from the `--ids` list.** The
list was read with pandas' `sep=None` delimiter sniffer. The file has one
column, so there is no delimiter to find, and on a file whose first line is
`plasmid` the sniffer settles on **`s`** — which splits every id containing
that letter. `FX_TIER_ges_1.1` became `FX_TIER_ge`, matched nothing, and
vanished from the run with no error beyond a line saying one more plasmid was
"requested" than found. Replaced with an explicit line-by-line parse that
splits only on tab, comma and semicolon. Whether this bit the real run depends
on the accessions in `kp_plasmid_ids.tsv`; it is worth re-counting the shipped
10,114 against that file.

**`build_web_extras.py` crashed on a fresh `--out-dir`.** It never created the
directory, so a path that does not already exist failed inside `write_text()`
with a bare `FileNotFoundError` that reads like a missing input. One
`mkdir(parents=True, exist_ok=True)`.

## A third thing worth a decision: two different "hub"s

`export_graph.py` writes two node fields with the same name and different
meanings. `is_hub` is PLING's real hub set — the plasmids PLING withholds
because they bridge many communities, and the ones the spread score treats
specially. `hub` is something else entirely: the most-connected plasmid *within
each drawn community*, computed from the exported graph's degrees
(`export_graph.py:586-587`). On the fixture that is 6 real hubs against 16
graph hubs, disagreeing on 20 of 70 plasmids.

`index.html:834` ORs the two, and `index.html:782` shows a "hub plasmid" chip
for `a.hub`, so the website labels an arbitrary most-connected member of every
community a hub. The shipped `data.js` has the same structure. It is a display
bug rather than a scoring one — the score uses `is_hub` — but the chip tells
the reader something untrue, and the "Colour by" menu relabels `is_hub` to
"hub" on top of it.

## Run the verification first

Nothing here should be trusted without it:

```bash
python verify_reconstruction.py --data-js /path/to/PlasmidSurfer/wesbite/data.js
```

It currently reports all checks passing against the shipped 10,114 plasmids.

## Trust level, function by function

This matters more than the code. The reconstruction was fitted to the shipped
scores, so some parts are pinned exactly by the data and others are informed
guesses. Do not treat them alike.

| Function | Status | What the evidence is |
| --- | --- | --- |
| `amr_tier()` | **Exact** | Reproduces the tier label and `n_carbapenemases` for all 10,114 plasmids. The gene lists were fitted to the data over its 372 distinct symbols, so they are the original's partition, not a guess. |
| `to_percentile()` | **Exact** | The midrank definition is forced: 4,182 plasmids tied at zero AMR all display 20.7, which is only `(1+4182)/2/10114`. |
| `spread_score()` | **Exact** | Reproduces all 10,114 spread percentiles, hubs included. The ranking level and normalisation were determined by search, not assumed — see below. |
| `community_C` (the gap) | **Exact** | Reproduces every shipped `community_gap`. |
| `potential_wave` | **Bracketed** | All 164 shipped flags are reproduced, and the candidate set is a 353-plasmid superset. Conditions 1, 2 and 4 are exact. Condition 3 cannot be settled from `data.js` — see below. |
| `mobility_rank_score()` | **Structure only** | Base tiers and bonus structure as documented, and the implied percentiles match the eight observed groups with the right counts. Which plasmid carried which machinery is unverifiable without `typing.csv`. |
| `community_A`, `community_B` | **Guessed** | Diagnostic-only variants that never reach the website. The redundancy report's prose is the whole specification that survives. Do not put them on a slide. |
| `ecology_score` | **Guessed** | Exported to `data.js` and offered in the website's "Colour by" menu, but unused in the verdict. |
| `amr_score_from_kleborate()` | **Unexercised** | The shipped data came from the AMRFinder workbook; this branch has never run on the real inputs. |

## Two things the fitting settled that the docs get wrong

**Spread is ranked per lineage, with `rank(pct=True)`.** `docs/methods.md` says
each component is "rank-transformed to 0–1", which reads as a min–max. It is
not. Min–max normalising reproduces 4,082 of 8,965 non-hub percentiles;
`rank(pct=True)` over the ~2,038 lineages reproduces all 10,114. Ranking per
plasmid instead reproduces 2,939 and no hubs at all.

**Condition 4 of the wave flag is leave-one-out.** `docs/methods.md` says "at
least 20% of the lineage carries high-grade resistance", which reads as a
whole-lineage fraction. Five shipped flags belong to lineages where the
whole-lineage fraction is below 0.20 and the neighbour-only fraction is not.
The clearest case is `subcommunity_6327`: 6 members, 1 high-grade, so 1/6 =
0.167 fails and 1/5 = 0.200 passes, and 5 of its plasmids are flagged. The
condition therefore does less work than its description claims — a lineage of
six with a single carbapenemase member clears a threshold written to mean "not
just one odd neighbour".

## Why the wave flag cannot be reproduced exactly from `data.js`

Condition 3 compares **raw** mobility against 0.60. `data.js` stores only the
mobility **percentile, rounded to one decimal**, and adjacent raw values can
round to the same displayed figure. A bare mobilisable plasmid (0.60, fails)
and a mobilisable plasmid with one machinery bonus (0.63, passes) can both
display 29.4.

The consequence is visible in the data: 15 of the 56 (lineage, percentile)
cells contain both flagged and unflagged plasmids that are **identical in every
field `data.js` carries**. In `subcommunity_7114`, for instance, 14 plasmids
are flagged and 3 are not, with the same gene list (none), the same gap (0.95),
the same replicon and the same length.

Run the verifier against `pipeline/data/typing.csv` to close this. Nothing else
is missing.

## Bugs found while fitting

**Carbapenemase counting is per gene symbol, not per family.** The shipped data
counts a bare `blaKPC` alongside `blaKPC-2` as *two* carbapenemases, which
promotes the plasmid to the top tier (1.00) on what is almost certainly one
enzyme reported twice. Seven plasmids reach "2+ carbapenemases" this way —
`NZ_CP066901.1`, `NZ_OM489426.1`, `NZ_MT920901.1`, `NZ_MT810353.1`,
`NZ_AP024793.1`, `NZ_MZ156798.1`, `NZ_CP026152.1` — six pairing bare `blaKPC`
with `blaKPC-2` and one pairing `blaKPC-3` with `blaKPC-31`. That is 7 of the
30 plasmids in the top tier, 23% of it.

`amr_tier()` reproduces this by default so the verification passes. Pass
`count_families=True` for the corrected rule; it moves those seven from 1.00 to
0.90, costing them about 7 points of overall score.

**`NEIGHBOUR_MIN = 0.95` excludes KPC and OXA-48.** Condition 1 requires a
lineage-mate at 0.95 or above, which is the metallo-carbapenemase tier. KPC and
OXA-48-like sit at 0.90, so a lineage whose worst member carries KPC never
raises the flag for its clean, mobile relatives. KPC is the most common
carbapenemase in this dataset — 1,252 plasmids carry it, against 645 for the
metallo tier. Whether that is intended is a question for whoever owns the
science, but it is not stated anywhere.

## Placing these files

Both modules go in a package named `plasmidsurfer` next to `scripts/`, i.e.
`pipeline/plasmidsurfer/`, which is where `score_klebsiella.py` and
`export_graph.py` look for them (`sys.path.insert` of the scripts' parent).
The existing `plasmid_surfer_risk/` package belongs to the separate, orphaned
ML model and should stay where it is or be renamed deliberately — its
`grouping.pling_communities()` takes a different argument list from the one the
pipeline calls, so merging the two packages without checking that will fail at
runtime rather than at import.
