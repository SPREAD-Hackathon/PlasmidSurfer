"""
Grouping plasmids into lineages.

WHY THIS FILE EXISTS SEPARATELY FROM plasmid_surfer_risk/grouping.py
--------------------------------------------------------------------
The repository already contains a `grouping.py`, under `plasmid_surfer_risk/`.
It belongs to an older generation of the code and its `pling_communities()`
takes a single argument, while `scripts/score_klebsiella.py:287` calls:

    grouping.pling_communities(args.pling, level=args.pling_level)

So the existing module cannot simply be renamed into place -- the call fails
with a TypeError. This version adds the `level` argument and keeps everything
else, including `mash_components()` and `assign_groups()`, API-compatible with
the original.

WHAT A "LINEAGE" IS
-------------------
PLING writes a typing table of (plasmid, type) where type looks like

    community_0_subcommunity_7133

Two levels can be read out of that string, and the difference matters:

  subcommunity  the default, and the right unit. 2,038 lineages over the
                scored set, median size 1, largest 902.
  community     far too coarse here. Almost everything lands in
                `community_0`, so "what does my lineage carry" stops
                discriminating and the spread axis collapses.

`--pling-level community` is kept because the flag exists, not because it is
advisable. The shipped website data was built at subcommunity level: every
community id in `wesbite/data.js` has the form
`pling_community_N_subcommunity_M`.

THE "pling_" PREFIX
-------------------
Lineage ids carry a `pling_` prefix, so `community_0_subcommunity_7133` becomes
`pling_community_0_subcommunity_7133`. This is not decoration: three other
places in the pipeline construct the same string independently
(`export_graph.py:423`, `build_web_extras.py:55`, and the hub relabelling in
`score_klebsiella.py`), and the website's community lookup fails silently --
an empty epidemiology panel, no error -- if the prefixes disagree. Changing it
means changing all four.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

PREFIX = "pling_"

# Strips the subcommunity suffix: 'community_0_subcommunity_7133' ->
# 'community_0'. Anchored at the end so a community whose own number contains
# the word is not mangled.
_SUBCOMMUNITY_SUFFIX = re.compile(r"_subcommunity_\w+$", re.I)

_FASTA_SUFFIX = re.compile(r"\.(fna|fasta|fa|gbk|gff)(\.gz)?$", re.I)

_HEADER_TOKENS = {"plasmid", "plasmid_id", "nuccore_acc", "id", "accession",
                  "type", "community", "subcommunity", "hub_plasmids"}


def log(m: str) -> None:
    print(m, file=sys.stderr, flush=True)


def _union_find(pairs) -> dict:
    """Connected components without pulling in networkx. Path-compressed."""
    parent: dict = {}

    def find(x):
        parent.setdefault(x, x)
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:          # path compression
            parent[x], x = root, parent[x]
        return root

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return {node: find(node) for node in parent}


def mash_components(mash_path: Path) -> pd.Series:
    """
    Connected components of the Mash similarity graph, as a PLING stand-in.

    `plsdb_mashdb_sim.tsv` is a headerless two-column edge list of accessions
    Mash considers similar. Returns a Series: accession -> 'mash_<id>'.

    Only a fallback. Mash similarity ignores rearrangements, which is the thing
    PLING's DCJ distance exists to measure, so components here are coarser and
    less meaningful as lineages.
    """
    edges = pd.read_csv(mash_path, sep="\t", header=None,
                        names=["a", "b"], dtype=str)
    if str(edges.iloc[0].a).lower() in {"nuccore_acc", "a", "source", "plasmid"}:
        edges = edges.iloc[1:]
    comp = _union_find(edges.itertuples(index=False, name=None))
    s = pd.Series(comp, name="group")
    codes = {root: f"mash_{i}" for i, root in enumerate(sorted(set(s.values)))}
    return s.map(codes)


def pling_communities(pling_path: Path,
                      level: str = "subcommunity") -> pd.Series | None:
    """
    Read a PLING typing table into a lineage id per plasmid.

    Parameters
    ----------
    pling_path : any 2+ column delimited file, with or without a header.
        Column 1 is the plasmid id, column 2 the PLING type. Plasmid ids named
        by filename ('NZ_CP139252.1.fna') have the suffix stripped.
    level : 'subcommunity' (default) or 'community'. See the module docstring
        for why subcommunity is the right unit on this dataset.

    Returns
    -------
    Series mapping accession -> 'pling_<type>', or None if the file is absent.
    Duplicate accessions keep their first occurrence.
    """
    if level not in {"subcommunity", "community"}:
        raise ValueError(
            f"level must be 'subcommunity' or 'community', got {level!r}")
    if not Path(pling_path).exists():
        return None

    df = pd.read_csv(pling_path, sep=None, engine="python", dtype=str,
                     header=None)
    if df.shape[1] < 2:
        raise SystemExit(
            f"{pling_path} has {df.shape[1]} column(s); the PLING typing "
            f"table needs at least two (plasmid, type).")

    # Drop a header row if the first cell looks like a column name rather than
    # an accession.
    first = str(df.iloc[0, 0]).strip().lower()
    if first in _HEADER_TOKENS:
        df = df.iloc[1:]

    ids = df.iloc[:, 0].astype(str).str.strip().str.replace(
        _FASTA_SUFFIX, "", regex=True)
    types = df.iloc[:, 1].astype(str).str.strip()

    if level == "community":
        types = types.str.replace(_SUBCOMMUNITY_SUFFIX, "", regex=True)

    s = pd.Series((PREFIX + types).values, index=ids.values, name="group")
    s = s[~s.index.duplicated(keep="first")]
    log(f"  PLING typing         : {len(s):>7,} plasmids, "
        f"{s.nunique():,} lineages at {level} level")
    return s


def assign_groups(typing: pd.DataFrame,
                  mash_path: Path | None = None,
                  pling_path: Path | None = None,
                  level: str = "subcommunity",
                  verbose: bool = True) -> pd.DataFrame:
    """
    Give every plasmid in `typing` a lineage id and record where it came from.

    Preference order: PLING, then Mash components, then the MOB-suite primary
    cluster, then a singleton. Used by the ML side of the project; the website
    pipeline calls `pling_communities()` directly and makes its own singletons.

    Returns a DataFrame indexed by NUCCORE_ACC with [group, group_source].
    """
    accs = typing["NUCCORE_ACC"].astype(str)
    out = pd.DataFrame(index=pd.Index(accs, name="NUCCORE_ACC"))
    out["group"] = pd.NA
    out["group_source"] = pd.NA

    if pling_path is not None:
        pl = pling_communities(pling_path, level=level)
        if pl is not None:
            hit = out.index.intersection(pl.index)
            out.loc[hit, "group"] = pl.reindex(hit).values
            out.loc[hit, "group_source"] = "pling"
            if verbose:
                log(f"  PLING communities    : {len(hit):>7,} plasmids "
                    f"({pl.loc[hit].nunique():,} lineages)")

    if mash_path is not None and Path(mash_path).exists():
        mc = mash_components(mash_path)
        todo = out.index[out.group.isna()]
        hit = todo.intersection(mc.index)
        out.loc[hit, "group"] = mc.reindex(hit).values
        out.loc[hit, "group_source"] = "mash"
        if verbose:
            log(f"  Mash components      : {len(hit):>7,} plasmids")

    if "primary_cluster_id" in typing.columns:
        mob = pd.Series(("mob_" + typing["primary_cluster_id"].astype(str)).values,
                        index=accs.values)
        mob = mob[~mob.index.duplicated(keep="first")]
        todo = out.index[out.group.isna()]
        out.loc[todo, "group"] = mob.reindex(todo).values
        out.loc[todo, "group_source"] = "mob_cluster"
        if verbose and len(todo):
            log(f"  MOB-suite fallback   : {len(todo):>7,} plasmids")

    orphan = out.group.isna()
    if orphan.any():
        out.loc[orphan, "group"] = ["solo_" + a for a in out.index[orphan]]
        out.loc[orphan, "group_source"] = "singleton"

    if verbose:
        sizes = out.group.value_counts()
        log(f"  TOTAL                : {len(out):>7,} plasmids in "
            f"{out.group.nunique():,} groups "
            f"(median size {sizes.median():.0f}, max {sizes.max():,})")
    return out
