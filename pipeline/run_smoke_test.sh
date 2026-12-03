#!/usr/bin/env bash
#
# End-to-end smoke test for the PlasmidSurfer pipeline.
#
# Runs all four steps against a small synthetic dataset, so the pipeline can be
# exercised without the ~420 MB of real PLSDB/PLING inputs. It checks that the
# code runs and that the outputs have the shape the website expects. It does
# NOT check that the science is right -- for that, run
# `verify_reconstruction.py` against the shipped `wesbite/data.js`.
#
#     ./run_smoke_test.sh              # work in a temp dir, clean up after
#     ./run_smoke_test.sh /tmp/fx      # keep the fixture and outputs there
#
# Exit status is 0 only if every step succeeded and every assertion held.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON:-python3}"

WORK="${1:-}"
CLEAN=0
if [[ -z "$WORK" ]]; then
    WORK="$(mktemp -d)"
    CLEAN=1
fi
mkdir -p "$WORK"

step() { printf '\n\033[1m== %s\033[0m\n' "$*"; }
ok()   { printf '   \033[32mok\033[0m   %s\n' "$*"; }
die()  { printf '   \033[31mFAIL\033[0m %s\n' "$*" >&2; exit 1; }

cleanup() { [[ "$CLEAN" == 1 ]] && rm -rf "$WORK"; }
trap cleanup EXIT

# ---------------------------------------------------------------------------
step "0. Imports"
# A missing `plasmidsurfer` package is the failure this repository is most
# likely to hit, so name it before anything else runs.
"$PY" - <<'EOF' || die "plasmidsurfer package does not import"
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
EOF
cd "$HERE"
"$PY" -c "
import sys; sys.path.insert(0, '.')
from plasmidsurfer import cargo, grouping, kleb_scores, metadata, ranking
import inspect
sig = inspect.signature(grouping.pling_communities)
assert 'level' in sig.parameters, 'pling_communities is missing the level= argument'
print('   five modules import; pling_communities%s' % sig)
" || die "import check failed"
ok "plasmidsurfer imports and has the signature score_klebsiella.py calls"

# ---------------------------------------------------------------------------
step "1. Build the synthetic fixture"
"$PY" "$HERE/testdata/make_fixture.py" --out-dir "$WORK" >/dev/null || die "fixture generation"
for f in typing.csv nuccore.csv taxonomy.csv biosample.csv typing.tsv \
         hub_plasmids.csv all_plasmids_distances.tsv kp_plasmid_ids.tsv \
         Pling_AMR_Kleborate_Master_10116.xlsx; do
    [[ -s "$WORK/$f" ]] || die "fixture is missing $f"
done
ok "fixture written to $WORK"

# ---------------------------------------------------------------------------
step "2. score_klebsiella.py"
"$PY" scripts/score_klebsiella.py \
    --typing         "$WORK/typing.csv" \
    --amrfinder-xlsx "$WORK/Pling_AMR_Kleborate_Master_10116.xlsx" \
    --pling          "$WORK/typing.tsv" \
    --hubs           "$WORK/hub_plasmids.csv" \
    --nuccore        "$WORK/nuccore.csv" \
    --taxonomy       "$WORK/taxonomy.csv" \
    --biosample      "$WORK/biosample.csv" \
    --ids            "$WORK/kp_plasmid_ids.tsv" \
    --require-species "Klebsiella pneumoniae" \
    --min-length 1000 \
    --out "$WORK/kp_scores.tsv" > "$WORK/step2.log" 2>&1 \
    || { cat "$WORK/step2.log"; die "score_klebsiella.py"; }

"$PY" - "$WORK/kp_scores.tsv" <<'EOF' || die "scores table is wrong"
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t")
# The score table's id column is `plasmid`; the percentiles are the
# capitalised columns (AMR_score, Mobility_score, Spread_score) while the
# lower-case `mobility_score` / `spread_score` are the raw 0-1 values.
need = {"plasmid", "AMR_score", "Mobility_score", "Spread_score",
        "amr_tier", "community", "potential_wave"}
missing = need - set(d.columns)
assert not missing, f"missing columns: {sorted(missing)}"
# 72 ids are requested and 2 of them are sub-kilobase, so 70 must survive.
# 69 means the --ids list was parsed with pandas' delimiter sniffer, which
# picks "s" on a one-column file and truncates ids containing that letter.
assert len(d) == 70, f"expected 70 scored plasmids, got {len(d)}"
for c in ("AMR_score", "Mobility_score", "Spread_score"):
    assert d[c].between(0, 100).all(), f"{c} out of 0-100"
assert d.potential_wave.sum() > 0, "no potential_wave flags -- the fixture sets some"
print(f"   {len(d)} plasmids x {d.shape[1]} columns, "
      f"{int(d.potential_wave.sum())} wave flags")
EOF
ok "scored 70 plasmids"

# ---------------------------------------------------------------------------
step "3. export_graph.py"
"$PY" scripts/export_graph.py \
    --scores       "$WORK/kp_scores.tsv" \
    --pling        "$WORK/all_plasmids_distances.tsv" \
    --pling-typing "$WORK/typing.tsv" \
    --nuccore      "$WORK/nuccore.csv" \
    --taxonomy     "$WORK/taxonomy.csv" \
    --biosample    "$WORK/biosample.csv" \
    --layout-iter 20 \
    --out "$WORK/data.js" > "$WORK/step3.log" 2>&1 \
    || { cat "$WORK/step3.log"; die "export_graph.py"; }
ok "wrote data.js"

# ---------------------------------------------------------------------------
step "4. build_web_extras.py"
"$PY" scripts/build_web_extras.py \
    --pling-typing "$WORK/typing.tsv" \
    --nuccore      "$WORK/nuccore.csv" \
    --taxonomy     "$WORK/taxonomy.csv" \
    --biosample    "$WORK/biosample.csv" \
    --data-js      "$WORK/data.js" \
    --out-dir      "$WORK/web" > "$WORK/step4.log" 2>&1 \
    || { cat "$WORK/step4.log"; die "build_web_extras.py"; }
ok "wrote community_countries.js and community_timeline.js"

# ---------------------------------------------------------------------------
step "5. The website's three data files agree"
# data.js is JavaScript, not JSON, so it is checked the way the browser reads
# it: as source assigning to `window`. Node is used when present; otherwise the
# assignment is turned into JSON by hand so the test still runs.
"$PY" - "$WORK" <<'EOF' || die "output cross-check"
import json, pathlib, re, sys
w = pathlib.Path(sys.argv[1])

def load(path, var):
    txt = path.read_text()
    i = txt.index("window." + var)
    body = txt[txt.index("=", i) + 1:].strip()
    return json.loads(body.rstrip().rstrip(";"))

g  = load(w / "data.js", "PLASMID_GRAPH")
cc = load(w / "web/community_countries.js", "COMMUNITY_COUNTRIES")
tl = load(w / "web/community_timeline.js", "COMMUNITY_TIMELINE")

assert len(g["nodes"]) == 70, f"{len(g['nodes'])} nodes, expected 70"
assert g["edges"], "no edges"
for key in ("verdict", "overall_score", "amr_score", "mobility_score",
            "spread_score", "potential_wave"):
    assert key in g["metadata_columns"], f"{key} missing from the Colour by list"
    assert key in g["nodes"][0], f"{key} missing from the nodes"

# Every community the extras name must exist in the graph, or the website's
# "Show on map" button opens an empty panel with no error.
in_graph = {n["community"] for n in g["nodes"]}
orphan = (set(cc) | set(tl)) - in_graph
assert not orphan, f"extras name communities absent from data.js: {sorted(orphan)}"

verdicts = {n["verdict"] for n in g["nodes"]}
print(f"   {len(g['nodes'])} nodes, {len(g['edges'])} edges, "
      f"{len(in_graph)} communities, verdicts: {sorted(verdicts)}")
print(f"   {len(cc)} communities on the map, {len(tl)} on the timeline")
EOF
ok "data.js, community_countries.js and community_timeline.js are consistent"

# ---------------------------------------------------------------------------
step "6. The species guard actually rejects"
# The fixture contains one deliberately non-pneumoniae plasmid, left out of
# kp_plasmid_ids.tsv. Scoring it with --require-species must fail. A guard that
# never fires is a guard that is not wired up.
cut -f1 "$WORK/kp_plasmid_ids.tsv" > "$WORK/ids_plus_wrongsp.tsv"
grep -o '^FX_WRONGSP[^,]*' "$WORK/typing.csv" >> "$WORK/ids_plus_wrongsp.tsv"
if "$PY" scripts/score_klebsiella.py \
        --typing         "$WORK/typing.csv" \
        --amrfinder-xlsx "$WORK/Pling_AMR_Kleborate_Master_10116.xlsx" \
        --pling          "$WORK/typing.tsv" \
        --nuccore        "$WORK/nuccore.csv" \
        --taxonomy       "$WORK/taxonomy.csv" \
        --biosample      "$WORK/biosample.csv" \
        --ids            "$WORK/ids_plus_wrongsp.tsv" \
        --require-species "Klebsiella pneumoniae" \
        --out "$WORK/should_not_exist.tsv" > "$WORK/step6.log" 2>&1; then
    die "--require-species accepted a non-pneumoniae plasmid"
fi
grep -q "are not Klebsiella pneumoniae" "$WORK/step6.log" \
    || die "the run failed, but not on the species guard (see $WORK/step6.log)"
ok "non-pneumoniae plasmid rejected, as it should be"

# ---------------------------------------------------------------------------
printf '\n\033[32mAll smoke-test steps passed.\033[0m\n'
if [[ "$CLEAN" == 1 ]]; then
    echo "(outputs were written to a temp dir and removed; pass a path to keep them)"
else
    echo "Outputs kept in $WORK"
fi
