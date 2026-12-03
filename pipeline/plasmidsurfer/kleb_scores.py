"""
Percentile conversion, lineage-level ("community") scores, and the
potential-wave flag.

RECONSTRUCTED MODULE -- READ THIS FIRST
---------------------------------------
The original `plasmidsurfer/kleb_scores.py` is not in the repository and is not
in its git history, although `scripts/score_klebsiella.py` imports it. This is
a reconstruction. Trust level per function:

  to_percentile()           VERIFIED. The midrank definition is pinned exactly
                            by the shipped data: 4,182 plasmids with no AMR
                            gene all display 20.7, which is
                            (1 + 4182) / 2 / 10114. A 'min' rank would give 0
                            and a 'max' rank 41.3, so no other method fits.

  community_scores()        potential_wave and community_C (the gap) are
                            VERIFIED against the shipped flags and gaps.
                            community_A, community_B and ecology_score are
                            UNVERIFIED -- see the warning on each. They do not
                            feed the website verdict.

  amr_score_from_kleborate() UNVERIFIED. The Kleborate branch was never used
                            for the shipped data; `score_klebsiella.py` ran
                            with --amrfinder-xlsx. Kept because the CLI still
                            offers --kleborate.

  compare_variants()        Diagnostic only, never feeds a score.

Run `python verify_reconstruction.py` to re-check all of this.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Potential-wave thresholds
# ---------------------------------------------------------------------------
# All four conditions must hold. Computed LEAVE-ONE-OUT: the neighbour
# statistics exclude the plasmid being scored, so a lone carbapenemase plasmid
# cannot flag itself.
#
# These four numbers are the least justified part of the scoring. They are
# round, they are on the raw 0-1 scale, and nothing in the original
# documentation derives them. In particular NEIGHBOUR_MIN = 0.95 means only
# the metallo-carbapenemase tier and above counts as "worse", so a lineage
# whose worst member carries KPC (0.90) or OXA-48 (0.90) never triggers the
# flag for its clean relatives. Whether that is intended is a question for
# whoever owns the science: it excludes the single most common carbapenemase
# in this dataset, KPC, which 1,252 plasmids carry.
NEIGHBOUR_MIN = 0.95     # a lineage-mate must be at least this bad
OWN_MAX = 0.50           # this plasmid must be below this
MOBILITY_MIN = 0.60      # strictly greater than; excludes bare mobilisable
LINEAGE_FRACTION = 0.20  # share of the lineage at or above HIGH_GRADE
HIGH_GRADE = 0.70        # "high-grade resistance" for condition 4


def log(m: str) -> None:
    print(m, file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
def to_percentile(s: pd.Series) -> pd.Series:
    """
    Convert a raw 0-1 score to its percentile within the scored set, 0-100.

    Midrank ties, so every member of a tied group gets the average of the
    ranks the group spans. NaN stays NaN and is excluded from the ranking, so
    a plasmid with no lineage does not drag everyone else's percentile down.

    THREE CONSEQUENCES WORTH KNOWING, all visible in the shipped data:

    1. There is a floor. A plasmid with no AMR gene displays 20.7, not 0,
       because 41.3% of the set is tied at zero and the midrank of that group
       is 20.7. The lowest achievable overall score is 13.5, not 0.

    2. Equal raw steps become unequal displayed steps. The spacing between
       tiers on screen is set by how many plasmids sit in each tier, not by how
       much worse each tier is. Raw 0.90 -> 0.95 is worth 12.6 displayed
       points; raw 0.60 -> 0.70 is worth 7.4. So the 0.45/0.35/0.20 weights are
       applied to a non-linear rescaling of the ladders, and the effective
       weight of any given tier gap depends on the population composition.

    3. Scores are SET-RELATIVE. Re-run on a different population -- more
       plasmids, a newer PLSDB, another species -- and every plasmid's
       displayed score changes without its biology changing. The website
       presents these as "88/100" and never uses the word percentile, which is
       the most likely way a user will misread the tool. Two scores are only
       comparable if they came from the same run.
    """
    vals = pd.to_numeric(s, errors="coerce")
    return vals.rank(pct=True, method="average") * 100.0


# ---------------------------------------------------------------------------
def community_scores(d: pd.DataFrame) -> pd.DataFrame:
    """
    Lineage-level scores, computed leave-one-out over each plasmid's
    lineage-mates.

    Parameters
    ----------
    d : one row per plasmid, indexed by accession, with at least
        `community`, `amr_severity` and `mobility_score` (all raw, 0-1).
        `compartments` and `country` are used by ecology_score when present.

    Returns
    -------
    DataFrame indexed like `d`:
        community          the lineage id, passed through
        community_size     members of the lineage, including this plasmid
        nb_amr_max         worst neighbour's AMR severity (leave-one-out)
        nb_amr_mean        mean neighbour AMR severity
        nb_mob_max         worst neighbour's mobility (leave-one-out)
        nb_high_frac       share of neighbours at or above HIGH_GRADE
        community_A        variant A, neighbour mobility weighted  (UNVERIFIED)
        community_B        variant B, neighbour cargo weighted     (UNVERIFIED)
        community_C        the gap: how much worse the lineage is than this
                           plasmid. max(0, nb_amr_max - own)        (VERIFIED)
        ecology_score      lineage breadth composite               (UNVERIFIED)
        potential_wave     the four-condition flag                 (VERIFIED)

    A plasmid alone in its lineage has no neighbours, so every neighbour
    statistic is NaN and potential_wave is False. PLING hub plasmids arrive
    here as singletons by design -- a hub has no lineage, so "what does my
    lineage carry" is not a meaningful question about it.
    """
    comm = d["community"].astype(str)
    amr = pd.to_numeric(d.get("amr_severity"), errors="coerce").fillna(0.0)
    mob = pd.to_numeric(d.get("mobility_score"), errors="coerce").fillna(0.0)

    g_amr = amr.groupby(comm)
    g_mob = mob.groupby(comm)

    size = comm.groupby(comm).size()
    sum_amr = g_amr.sum()
    max_amr = g_amr.max()
    # Second largest, needed so that leave-one-out on the maximum does not
    # return the plasmid's own value when it IS the maximum.
    second_amr = g_amr.apply(lambda s: s.nlargest(2).iloc[-1]
                             if len(s) > 1 else np.nan)
    sum_high = (amr >= HIGH_GRADE).astype(float).groupby(comm).sum()
    sum_mob = g_mob.sum()
    max_mob = g_mob.max()
    second_mob = g_mob.apply(lambda s: s.nlargest(2).iloc[-1]
                             if len(s) > 1 else np.nan)

    n = size.reindex(comm).values
    n_others = n - 1.0
    with np.errstate(invalid="ignore", divide="ignore"):
        nb_amr_mean = np.where(
            n_others > 0,
            (sum_amr.reindex(comm).values - amr.values) / n_others, np.nan)
        nb_mob_mean = np.where(
            n_others > 0,
            (sum_mob.reindex(comm).values - mob.values) / n_others, np.nan)
        nb_high_frac = np.where(
            n_others > 0,
            (sum_high.reindex(comm).values
             - (amr.values >= HIGH_GRADE).astype(float)) / n_others, np.nan)

    # Leave-one-out maximum: the group max, unless this plasmid is the unique
    # holder of it, in which case the runner-up.
    def loo_max(own, grp_max, grp_second):
        own_is_max = np.isclose(own, grp_max)
        return np.where(own_is_max, grp_second, grp_max)

    nb_amr_max = loo_max(amr.values, max_amr.reindex(comm).values,
                         second_amr.reindex(comm).values)
    nb_mob_max = loo_max(mob.values, max_mob.reindex(comm).values,
                         second_mob.reindex(comm).values)

    out = pd.DataFrame(index=d.index)
    out["community"] = comm
    out["community_size"] = n.astype(int)
    out["nb_amr_max"] = nb_amr_max
    out["nb_amr_mean"] = nb_amr_mean
    out["nb_mob_max"] = nb_mob_max
    out["nb_high_frac"] = nb_high_frac

    # --- variant C: the gap. This one is verified. --------------------------
    out["community_C"] = np.clip(nb_amr_max - amr.values, 0.0, None)

    # --- variants A and B: UNVERIFIED -------------------------------------
    # These two exist only to be compared against each other in the redundancy
    # report at the end of score_klebsiella.py; neither reaches data.js or the
    # website. The report's own commentary says variant A "includes a
    # neighbour-mobility term" and warns that a high correlation with the
    # plasmid's own mobility means A is largely re-reporting it, and that
    # variant B is the neighbour-cargo variant. That prose is all the
    # specification that survives, so these formulas are a plausible
    # reconstruction and nothing more. Do not put them on a slide.
    out["community_A"] = (0.5 * np.nan_to_num(nb_amr_mean, nan=0.0)
                          + 0.5 * np.nan_to_num(nb_mob_mean, nan=0.0))
    out.loc[n_others <= 0, "community_A"] = np.nan
    out["community_B"] = np.nan_to_num(nb_amr_max, nan=0.0) * np.where(
        n_others > 0, 1.0, np.nan)

    # --- ecology score: UNVERIFIED and unused ------------------------------
    # The export writes BOTH ecology_score and spread_score onto every node
    # and offers both in the website's "Colour by" menu, but only spread_score
    # enters the verdict. In the shipped data the two differ for 10,085 of
    # 10,114 plasmids, so a user colouring the graph by ecology_score is
    # looking at a number that does not drive anything. Either wire it up or
    # drop it; shipping both is the part most likely to mislead.
    out["ecology_score"] = _ecology(d, comm, size)

    # --- the flag. Verified. ----------------------------------------------
    # ALL FOUR conditions are leave-one-out, including condition 4. That is
    # not obvious from docs/methods.md, which says "at least 20% of the
    # lineage" and reads as a whole-lineage fraction, but the data settles it:
    # of the 164 shipped flags, 5 belong to lineages whose WHOLE-lineage
    # fraction is below 0.20 and whose neighbour-only fraction is not. The
    # clearest case is subcommunity_6327, 6 members, 1 of them high-grade:
    # 1/6 = 0.167 fails, 1/5 = 0.200 passes, and 5 of its plasmids are flagged.
    #
    # Note the side effect. Because the plasmid itself is excluded, a lineage
    # of 6 with a single carbapenemase member clears a threshold written to
    # mean "not just one odd neighbour" on the strength of exactly one odd
    # neighbour. The condition does less work than its description claims.
    cond1 = pd.Series(nb_amr_max, index=d.index) >= NEIGHBOUR_MIN
    cond2 = amr < OWN_MAX
    cond3 = mob > MOBILITY_MIN
    cond4 = pd.Series(nb_high_frac, index=d.index) >= LINEAGE_FRACTION
    wave = (cond1 & cond2 & cond3 & cond4).fillna(False)
    wave[n_others <= 0] = False
    out["potential_wave"] = wave.astype(bool)

    log(f"  lineages                 : {size.size:,}")
    log(f"  potential_wave           : {int(wave.sum()):,} "
        f"({100.0 * wave.mean():.2f}%)")
    return out


def _ecology(d: pd.DataFrame, comm: pd.Series, size: pd.Series) -> pd.Series:
    """
    Lineage breadth across countries, compartments and host species.

    UNVERIFIED reconstruction. Unlike spread_score() this deliberately leaves
    lineage size OUT of the composite and adds host-species breadth, which is
    the only reading that makes it a different quantity from spread rather
    than a duplicate of it. The shipped values differ from spread_score for
    all but 29 plasmids, which is consistent with that, but it does not pin
    the formula.
    """
    def rank01(s: pd.Series) -> pd.Series:
        v = pd.to_numeric(s, errors="coerce").fillna(0.0)
        if v.nunique() <= 1:
            return pd.Series(0.0, index=s.index)
        r = v.rank(method="average")
        return (r - r.min()) / (r.max() - r.min())

    def count_multi(series: pd.Series) -> int:
        seen: set[str] = set()
        for val in series.dropna():
            for part in str(val).split(","):
                p = part.strip()
                if p and p.lower() != "nan":
                    seen.add(p)
        return len(seen)

    grouped = d.groupby(comm)
    countries = (grouped["country"].nunique() if "country" in d.columns
                 else pd.Series(0, index=size.index))
    compartments = (grouped["compartments"].apply(count_multi)
                    if "compartments" in d.columns
                    else pd.Series(0, index=size.index))
    species = (grouped["host_species"].nunique()
               if "host_species" in d.columns
               else pd.Series(0, index=size.index))

    eco = (0.40 * rank01(countries)
           + 0.40 * rank01(compartments)
           + 0.20 * rank01(species))
    return pd.Series(eco.reindex(comm).values, index=d.index)


# ---------------------------------------------------------------------------
def amr_score_from_kleborate(kb: pd.DataFrame) -> pd.DataFrame:
    """
    Collapse a Kleborate `kpsc__amr` table to one gene list per plasmid.

    UNVERIFIED. The shipped data was produced from the AMRFinderPlus workbook,
    not from Kleborate, so this branch has never run against the real inputs.
    The returned `amr_genes` column feeds ranking.amr_tier() exactly as the
    AMRFinder branch does, so the ladder is shared and only the parsing differs.

    Kleborate reports resistance by DRUG CLASS COLUMN rather than one row per
    hit, which is why this needs its own parser: the gene symbols sit inside
    semicolon-separated class columns such as `Bla_carb_acquired`.
    """
    df = kb.copy()
    df.columns = [str(c).strip() for c in df.columns]

    id_col = next((c for c in df.columns
                   if c.lower() in ("strain", "plasmid", "sample", "name",
                                    "nuccore_acc", "assembly")), df.columns[0])

    # Every column Kleborate uses for acquired determinants. Intrinsic and
    # truncation columns are deliberately excluded: they describe the host
    # chromosome, not plasmid cargo.
    gene_cols = [c for c in df.columns
                 if ("acquired" in c.lower()
                     or c.lower().endswith("_acquired")
                     or c.lower() in ("amr_genes", "resistance_genes"))
                 and "truncat" not in c.lower()
                 and "intrinsic" not in c.lower()]
    if not gene_cols:
        raise SystemExit(
            "No acquired-resistance columns found in the Kleborate table. "
            f"Columns: {list(df.columns)[:12]}")

    def row_genes(row) -> str:
        found: set[str] = set()
        for c in gene_cols:
            v = row[c]
            if v is None or (isinstance(v, float) and np.isnan(v)):
                continue
            for part in str(v).split(";"):
                # Kleborate decorates symbols with confidence markers:
                # '*' inexact match, '?' low coverage, '^' truncation,
                # '-<n>%' identity. Strip them so the symbol matches the
                # AMRFinder spelling the ladder expects.
                g = part.strip().strip("*?^").split(" ")[0]
                g = g.split("-%")[0].strip()
                if g and g not in {"-", "0", "nan"}:
                    found.add(g)
        return ";".join(sorted(found))

    out = pd.DataFrame(index=df[id_col].astype(str))
    out["amr_genes"] = [row_genes(r) for _, r in df.iterrows()]
    out.index.name = "NUCCORE_ACC"
    return out[~out.index.duplicated(keep="first")]


# ---------------------------------------------------------------------------
def compare_variants(d: pd.DataFrame) -> pd.DataFrame:
    """
    Spearman matrix over the score variants, for the redundancy report.

    Purely diagnostic: it tells you whether two community-score variants are
    measuring different things, and whether a variant is quietly re-reporting
    a score it is supposed to be independent of. Nothing here feeds a verdict.
    """
    cols = [c for c in ["amr_severity", "mobility_score", "community_A",
                        "community_B", "community_C", "ecology_score",
                        "spread_score"]
            if c in d.columns]
    return d[cols].corr(method="spearman")
