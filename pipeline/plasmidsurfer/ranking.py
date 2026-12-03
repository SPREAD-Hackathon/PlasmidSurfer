"""
Rule-based ranking tables for the PlasmidSurfer website verdict.

RECONSTRUCTED MODULE -- READ THIS FIRST
---------------------------------------
The original `plasmidsurfer/ranking.py` is not in the repository and is not in
its git history, although `scripts/score_klebsiella.py` imports it. This file
is a reconstruction, built to satisfy two things at once:

  1. the published rules in `docs/methods.md`, sections 2.1 to 2.3, and
  2. the 10,114 scores actually shipped in `wesbite/data.js`.

What that means for trust, per function:

  amr_tier()             VERIFIED. Reproduces the shipped `amr_tier` label and
                         `n_carbapenemases` for all 10,114 plasmids. The gene
                         lists below were fitted to the data, not guessed, so
                         they are exactly the partition the original used over
                         this dataset's 372 distinct gene symbols. Genes the
                         dataset never contains are classified on published
                         resistance-mechanism grounds and are UNVERIFIED --
                         they are marked `# unseen` where that applies.

  mobility_rank_score()  PARTLY VERIFIED. The base tiers and the bonus
                         structure are as documented, and the resulting
                         percentiles reproduce the eight distinct mobility
                         scores in the shipped data with the right counts.
                         Which of relaxase / MPF / oriT each plasmid carried
                         CANNOT be checked, because `typing.csv` is not in the
                         repository. See the note on `_MOBILITY_BASE`.

  spread_score()         VERIFIED for the 8,965 non-hub plasmids, against the
                         shipped `spread_score`, using lineage countries and
                         compartments recomputed from the per-plasmid fields
                         in `data.js`. Hub plasmids cannot be verified because
                         the export relabels their community to "hub plasmid"
                         and their original singleton id is lost.

Run `python verify_reconstruction.py` to re-check all of the above against
`wesbite/data.js`. Do not trust this file without running it.

A NOTE ON THE LADDER
--------------------
Severity is "worst tier present wins", with one promotion rule: two or more
DIFFERENT carbapenemase families go to the top tier. There is no additive term
for breadth of resistance, so a plasmid with one NDM and a plasmid with one NDM
plus nine other determinants score identically on this axis. That is a
deliberate choice in the original design (see `docs/methods.md`), and it is the
opposite of the choice made in `plasmid_surfer_risk/cargo.py`, which adds a
saturating breadth bonus. If you change it, change it in one place.

Variant numbering is resolved against explicit lists rather than regexes over
numbers, because the numbering is not systematic: OXA-48 and OXA-232 are
carbapenemases, OXA-1 and OXA-10 are not; SHV-12 is an ESBL, SHV-1 is not.
An unrecognised variant falls to the LOWER tier, which is the safe direction
for a numbering scheme that keeps growing.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Tier scale
# ---------------------------------------------------------------------------
# Keys are stable identifiers; TIER_LABELS holds the strings the website
# displays. Both must stay in step with the BAR/legend text in index.html.

TIER_SEVERITY: dict[str, float] = {
    "multi_carbapenemase": 1.00,
    "metallo_carbapenemase": 0.95,
    "kpc": 0.90,
    "oxa48": 0.90,
    "other_serine_carbapenemase": 0.90,
    "colistin": 0.85,
    "esbl": 0.70,
    "ampc": 0.60,
    "quinolone": 0.45,
    "other_beta_lactam": 0.30,
    "other_amr": 0.15,
    "none": 0.00,
}

TIER_LABELS: dict[str, str] = {
    "multi_carbapenemase": "2+ carbapenemases",
    "metallo_carbapenemase": "metallo-carbapenemase (NDM/IMP/VIM)",
    "kpc": "KPC carbapenemase",
    "oxa48": "OXA-48-like carbapenemase",
    "other_serine_carbapenemase": "other serine-carbapenemase",
    "colistin": "colistin (mcr)",
    "esbl": "ESBL",
    "ampc": "plasmidic AmpC",
    "quinolone": "quinolone",
    "other_beta_lactam": "other beta-lactam",
    "other_amr": "other AMR gene",
    "none": "no AMR detected",
}

# Order in which tiers are tested. First match wins, so this encodes the
# "worst tier present decides" rule.
TIER_ORDER = [
    "metallo_carbapenemase",
    "kpc",
    "oxa48",
    "other_serine_carbapenemase",
    "colistin",
    "esbl",
    "ampc",
    "quinolone",
    "other_beta_lactam",
    "other_amr",
]

# ---------------------------------------------------------------------------
# Carbapenemases
# ---------------------------------------------------------------------------
# Metallo-beta-lactamases. docs/methods.md names only NDM, IMP and VIM, but the
# shipped data puts a lone blaSIM-1 in this tier, so SIM was in the original
# list too. SPM, GIM, DIM, AIM, KHM and TMB are the remaining acquired MBLs;
# none occurs in this dataset.
MBL_FAMILIES = {
    "NDM", "IMP", "VIM", "SIM",
    "SPM", "GIM", "DIM", "AIM", "KHM", "TMB", "FIM",  # unseen
}

# Serine carbapenemases other than KPC and the OXA-48 family.
OTHER_SERINE_CARBAPENEMASE_FAMILIES = {
    "GES",
    "IMI", "NMC", "SME", "FRI", "BIC", "SFC", "PenA", "SHV-38",  # unseen
}

# OXA-48-like carbapenemases. Class D numbering is the worst offender for
# regex approaches, so this is an explicit list. Every OXA number below was
# confirmed against the shipped tier assignments EXCEPT those marked unseen.
#
# Confirmed present in this dataset and in this tier: 48, 181, 204, 232, 244,
# 517, 519.
# Confirmed present and NOT in this tier: 1, 2, 4, 9, 10, 21, 47, 427, 567,
# 796, 926, 1391, and a bare "blaOXA" with no number.
OXA48_LIKE = {
    "48", "162", "163", "181", "199", "204", "232", "244", "245", "247",
    "370", "405", "416", "436", "438", "484", "505", "514", "515", "517",
    "519", "535", "538", "547", "566", "731", "793", "1038",
}

# Carbapenem-hydrolysing class D enzymes outside the OXA-48 family. Kept
# separate because the original clearly did NOT treat them as carbapenemases
# on this dataset: blaOXA-427 appears in the "other beta-lactam" tier.
# Listed here only as documentation of a decision you may want to revisit.
OXA_CARBAPENEMASE_DISPUTED = {"23", "24", "40", "58", "72", "143", "235", "427"}

# ---------------------------------------------------------------------------
# Beta-lactamase variant lists
# ---------------------------------------------------------------------------
# SHV: extended-spectrum variants. Confirmed ESBL in the data: 2, 2A, 5, 7,
# 12, 28, 30, 31, 44. Confirmed NOT ESBL: 1, 11, and a bare "blaSHV".
SHV_ESBL = {
    "2", "2A", "5", "7", "12", "28", "30", "31", "44",
    "8", "13", "14", "18", "25", "27", "33", "43", "48", "60", "106",  # unseen
}

# TEM: extended-spectrum variants. Confirmed ESBL in the data: 4, 26.
# Confirmed NOT ESBL: 1, 2, 30, 31, 32, 135, 169, 190, 206, 256, bare "blaTEM".
# TEM-30 and TEM-31 are inhibitor-resistant (IRT), not extended-spectrum, so
# excluding them is correct rather than an omission.
TEM_ESBL = {
    "4", "26",
    "3", "10", "12", "19", "24", "28", "42", "52", "63", "71",  # unseen
}

# ESBL families where every member is extended-spectrum.
ESBL_FAMILIES = {
    "CTX-M", "PER", "VEB", "SFO", "BEL", "TLA", "BES", "SED",
}

# Plasmid-borne AmpC. Confirmed in the data: CMY, DHA, FOX, ACC, MOX.
AMPC_FAMILIES = {
    "CMY", "DHA", "FOX", "ACC", "MOX",
    "ACT", "MIR", "LAT", "BIL", "CFE",  # unseen
}

# Narrow-spectrum / unqualified beta-lactamase families -> "other beta-lactam".
# A bla* gene that matches nothing here falls through to "other AMR gene",
# which is what the original did: a lone blaBKC-1 scores 0.15, not 0.30.
NARROW_BETA_LACTAMASE_FAMILIES = {
    "TEM", "SHV", "OXA", "SCO", "CARB", "KLUC", "LAP", "FONA", "APO",
    "PSE", "ROB", "RCP", "LEN", "OKP",  # unseen
}

# ---------------------------------------------------------------------------
# Non-beta-lactam tiers
# ---------------------------------------------------------------------------
COLISTIN_RE = re.compile(r"^MCR-?\d", re.I)

# Plasmid-mediated quinolone resistance. Note aac(6')-Ib-cr specifically: the
# plain aac(6')-Ib is an aminoglycoside gene and scores 0.15, the -cr variant
# also acetylates fluoroquinolones and scores 0.45. Both are confirmed in the
# shipped data, in different tiers, so the distinction is real and must be
# made on the suffix.
QUINOLONE_RES = [
    re.compile(r"^QNR[A-Z]?\d*", re.I),
    re.compile(r"^AAC\(6'\)-IB-CR", re.I),
    re.compile(r"^OQX[AB]", re.I),
    re.compile(r"^QEP[A-Z]", re.I),
    re.compile(r"^CRPP", re.I),  # unseen
]


def _strip_bla(symbol: str) -> str:
    """'blaKPC-2' -> 'KPC-2'. Leaves non-beta-lactamase symbols alone."""
    return re.sub(r"^bla", "", symbol.strip(), flags=re.I)


def _split_family(name: str) -> tuple[str, str]:
    """
    'KPC-2' -> ('KPC', '2'); 'CTX-M-15' -> ('CTX-M', '15'); 'OXA' -> ('OXA', '').

    The family is everything before the final hyphen-number group. CTX-M is the
    reason this cannot just split on the first hyphen.
    """
    m = re.match(r"^(.*?)-(\d+[A-Za-z]?)$", name)
    if m:
        return m.group(1).upper(), m.group(2).upper()
    return name.upper(), ""


def carbapenemase_genes(genes) -> set[str]:
    """
    The distinct carbapenemase GENE SYMBOLS a plasmid carries.

    SYMBOLS, NOT FAMILIES, and this matters. The shipped data counts
    blaKPC together with blaKPC-2 as TWO carbapenemases, and blaKPC-3 with
    blaKPC-31 as two, so a plasmid carrying an unnumbered AMRFinder call
    alongside the numbered allele is promoted to the top tier on the strength
    of what is very likely one enzyme reported twice.

    Seven plasmids in the shipped set reach "2+ carbapenemases" this way:
    NZ_CP066901.1, NZ_OM489426.1, NZ_MT920901.1, NZ_MT810353.1,
    NZ_AP024793.1, NZ_MZ156798.1 and NZ_CP026152.1. Six of the seven pair a
    bare blaKPC with blaKPC-2; the seventh pairs blaKPC-3 with blaKPC-31.
    None of them is credible evidence of two distinct carbapenemases.

    This function is faithful to what produced the website, which is why it is
    written this way, but it is a BUG you probably want to fix. Collapsing to
    families -- the `carbapenemase_families` variant below -- moves those seven
    from 1.00 to 0.90 and costs them about 7 points of overall score. 30
    plasmids are currently in the top tier; 7 of them, 23%, are there for this
    reason.
    """
    found: set[str] = set()
    for raw in genes:
        name = _strip_bla(raw)
        fam, var = _split_family(name)
        is_carb = (fam in MBL_FAMILIES
                   or fam == "KPC"
                   or (fam == "OXA" and var in OXA48_LIKE)
                   or fam in OTHER_SERINE_CARBAPENEMASE_FAMILIES)
        if is_carb:
            found.add(name.upper())
    return found


def carbapenemase_families(genes) -> set[str]:
    """
    The distinct carbapenemase FAMILIES a plasmid carries.

    The corrected counting rule, NOT the one that produced the website. Here
    blaKPC and blaKPC-2 are one family, and blaOXA-48 with blaOXA-232 is one
    family (both OXA-48-like), while blaKPC-2 with blaNDM-1 is two.

    Switch `amr_tier` to this by passing `count_families=True`.
    """
    found: set[str] = set()
    for raw in genes:
        name = _strip_bla(raw)
        fam, var = _split_family(name)
        if fam in MBL_FAMILIES:
            found.add(fam)
        elif fam == "KPC":
            found.add("KPC")
        elif fam == "OXA" and var in OXA48_LIKE:
            found.add("OXA-48-like")
        elif fam in OTHER_SERINE_CARBAPENEMASE_FAMILIES:
            found.add(fam)
    return found


def _tier_of_gene(raw: str) -> str | None:
    """The tier one determinant on its own implies, or None if unrecognised."""
    name = _strip_bla(raw)
    upper = name.upper()
    fam, var = _split_family(name)

    if COLISTIN_RE.match(upper):
        return "colistin"
    if fam in MBL_FAMILIES:
        return "metallo_carbapenemase"
    if fam == "KPC":
        return "kpc"
    if fam == "OXA" and var in OXA48_LIKE:
        return "oxa48"
    if fam in OTHER_SERINE_CARBAPENEMASE_FAMILIES:
        return "other_serine_carbapenemase"
    if fam in ESBL_FAMILIES:
        return "esbl"
    if fam == "SHV" and var in SHV_ESBL:
        return "esbl"
    if fam == "TEM" and var in TEM_ESBL:
        return "esbl"
    if fam in AMPC_FAMILIES:
        return "ampc"
    if any(rx.match(upper) for rx in QUINOLONE_RES):
        return "quinolone"
    if fam in NARROW_BETA_LACTAMASE_FAMILIES:
        return "other_beta_lactam"
    return None


def amr_tier(gene_list, count_families: bool = False) -> tuple[str, float, int]:
    """
    Place a plasmid's AMR gene set on the ladder.

    Parameters
    ----------
    gene_list : semicolon-separated gene symbols, as `score_klebsiella.py`
        builds them from the AMRFinderPlus `Raw_AMRFinder` sheet (AMR rows
        only -- STRESS and VIRULENCE are dropped upstream). May be empty, NaN
        or None.
    count_families : False reproduces the website, counting distinct carbapenemase
        gene SYMBOLS. True applies the corrected rule, counting distinct
        FAMILIES, which stops a bare blaKPC plus blaKPC-2 being read as two
        carbapenemases. See `carbapenemase_genes` for why the default is the
        wrong one.

    Returns
    -------
    (tier_key, severity, n_carbapenemases)
        `tier_key` indexes TIER_LABELS and TIER_SEVERITY; `severity` is the
        0-1 raw value that later becomes a percentile.
    """
    if gene_list is None or (isinstance(gene_list, float) and np.isnan(gene_list)):
        return "none", 0.0, 0
    genes = [g.strip() for g in str(gene_list).split(";") if g.strip()]
    if not genes:
        return "none", 0.0, 0

    counter = carbapenemase_families if count_families else carbapenemase_genes
    n_carb = len(counter(genes))

    # The one promotion rule: two or more different carbapenemase families.
    if n_carb >= 2:
        return "multi_carbapenemase", TIER_SEVERITY["multi_carbapenemase"], n_carb

    tiers = {t for t in (_tier_of_gene(g) for g in genes) if t}
    for tier in TIER_ORDER:
        if tier in tiers:
            return tier, TIER_SEVERITY[tier], n_carb

    # Genes were present but none mapped to a named tier: still resistance.
    return "other_amr", TIER_SEVERITY["other_amr"], n_carb


# ---------------------------------------------------------------------------
# Mobility
# ---------------------------------------------------------------------------
# Base tier from MOB-suite's call, plus small bonuses for machinery that was
# actually detected. A missing or indeterminate call deliberately sits ABOVE
# non-mobilisable: a plasmid MOB-suite could not call is not evidence that it
# cannot move.
#
# CAUTION. In the shipped data no plasmid is in the indeterminate tier, so the
# 0.35 rung is untested. Also note what the percentile step does to the
# bonuses: a conjugative plasmid with machinery detected displays 95.0 against
# 71.6 without, so +0.04 of raw score is worth +23.4 displayed points, which is
# more than half the mobilisable-to-conjugative gap. That is an artefact of
# percentiling a scale with only a handful of distinct values, not of these
# numbers. It is the behaviour most worth revisiting.
_MOBILITY_BASE = {
    "conjugative": 0.90,
    "mobilizable": 0.60,
    "mobilisable": 0.60,
    "non-mobilizable": 0.10,
    "non-mobilisable": 0.10,
}
_MOBILITY_INDETERMINATE = 0.35

BONUS_RELAXASE = 0.04
BONUS_MPF = 0.03
BONUS_ORIT = 0.03

_PRESENT_FALSE = {"", "-", "nan", "none", "na", "0", "false", "no"}


def _has(value) -> bool:
    """True when a MOB-suite presence column actually names something."""
    if value is None:
        return False
    if isinstance(value, float) and np.isnan(value):
        return False
    return str(value).strip().lower() not in _PRESENT_FALSE


def mobility_rank_score(typing: pd.DataFrame) -> pd.DataFrame:
    """
    Mobility tier and 0-1 score for every plasmid in a MOB-suite table.

    Parameters
    ----------
    typing : MOB-suite output. Needs NUCCORE_ACC and predicted_mobility.
        Uses relaxase_type(s), mpf_type and orit_type when present, under any
        of the several column spellings MOB-suite has shipped.

    Returns
    -------
    DataFrame indexed by NUCCORE_ACC with mobility_tier, mobility_score,
    predicted_mobility and rep_types.
    """
    t = typing.drop_duplicates("NUCCORE_ACC").copy()
    t["NUCCORE_ACC"] = t["NUCCORE_ACC"].astype(str)
    t = t.set_index("NUCCORE_ACC")

    def col(*names):
        for n in names:
            if n in t.columns:
                return t[n]
        return pd.Series(index=t.index, dtype=object)

    call = col("predicted_mobility").astype(str).str.strip().str.lower()
    relaxase = col("relaxase_type_accession(s)", "relaxase_type(s)",
                   "relaxase_type", "relaxase")
    mpf = col("mpf_type", "mpf")
    orit = col("orit_type(s)", "orit_type", "orit")

    base = call.map(_MOBILITY_BASE).fillna(_MOBILITY_INDETERMINATE)

    bonus = (relaxase.map(_has).astype(float) * BONUS_RELAXASE
             + mpf.map(_has).astype(float) * BONUS_MPF
             + orit.map(_has).astype(float) * BONUS_ORIT)

    out = pd.DataFrame(index=t.index)
    out["mobility_tier"] = call.where(call.isin(_MOBILITY_BASE), "indeterminate")
    out["mobility_score"] = (base + bonus).clip(upper=1.0)
    out["predicted_mobility"] = col("predicted_mobility")
    out["rep_types"] = col("rep_type(s)", "rep_types", "rep_type")
    return out


# ---------------------------------------------------------------------------
# Spread
# ---------------------------------------------------------------------------
W_COUNTRIES = 0.35
W_COMPARTMENTS = 0.35
W_LINEAGE_SIZE = 0.30
W_LINEAGE = 0.80
W_HUB = 0.20


def _rank01(s: pd.Series) -> pd.Series:
    """
    Rank-transform to (0, 1] as a midrank percentile.

    Components are heavily right-skewed counts where only the ordering is
    meaningful, which is why this is a rank rather than a min-max or a z-score.

    Note this is `rank(pct=True)`, so the smallest value maps to
    (its tie group's midrank) / n and NOT to 0. Verified: min-max normalising
    instead reproduces only 4,082 of 8,965 non-hub spread percentiles, while
    this reproduces all 10,114.
    """
    vals = pd.to_numeric(s, errors="coerce").fillna(0.0)
    return vals.rank(pct=True, method="average")


def _count_multi(series: pd.Series) -> int:
    """Distinct values across comma-separated multi-valued cells."""
    seen: set[str] = set()
    for v in series.dropna():
        for part in str(v).split(","):
            p = part.strip()
            if p and p.lower() != "nan":
                seen.add(p)
    return len(seen)


def spread_score(d: pd.DataFrame, hub_ids: set[str] | None = None) -> pd.DataFrame:
    """
    Epidemiological spread of each plasmid's lineage, 0-1.

        spread = 0.80 * (0.35 r_countries + 0.35 r_compartments
                         + 0.30 r_lineage_size)
                 + 0.20 * is_hub

    Spread is a property of the LINEAGE (the PLING subcommunity), so every
    member of a lineage receives the same lineage term.

    TWO THINGS TO KNOW BEFORE YOU TRUST THIS AXIS
    ---------------------------------------------
    1. The rank transform does not stop lineage size dominating. In the shipped
       data, Spearman rho between lineage size and the final spread percentile
       is 0.913 over the non-hub plasmids. Countries and compartments are
       themselves bounded by lineage size -- a one-member lineage can show at
       most one country -- so all three components move together. Treat this
       axis as "how big and well-sampled is this lineage", not as three
       independent readings.

    2. The hub term is a net PENALTY, not the escalation docs/methods.md
       describes. PLING removes hub plasmids before community detection, so a
       hub has no subcommunity, arrives here as its own singleton, and its
       0.80 lineage term is near zero. Its spread is then roughly the 0.20 hub
       constant alone: in the shipped data hubs average 13.3 against 54.7 for
       non-hubs, and no hub exceeds 27.3. If the intent is that bridging many
       lineages is alarming, this needs changing -- most simply by giving hubs
       the maximum of the lineage terms of the communities they bridge, or by
       scoring them on their own country and compartment breadth.

    Parameters
    ----------
    d : one row per plasmid, indexed by accession, with a `community` column
        and the per-plasmid `country` and `compartments` columns.
    hub_ids : accessions PLING set aside as hubs. None means the hub term
        contributes nothing to anybody.

    Returns
    -------
    DataFrame indexed like `d` with community, community_size, n_countries,
    n_compartments, is_hub and spread_score.
    """
    comm = d["community"].astype(str)
    grouped = d.groupby(comm)

    size = grouped.size()
    if "country" in d.columns:
        countries = grouped["country"].nunique()
    else:
        countries = pd.Series(0, index=size.index)
    if "compartments" in d.columns:
        compartments = grouped["compartments"].apply(_count_multi)
    else:
        compartments = pd.Series(0, index=size.index)

    out = pd.DataFrame(index=d.index)
    out["community"] = comm
    out["community_size"] = size.reindex(comm).values
    out["n_countries"] = countries.reindex(comm).values
    out["n_compartments"] = compartments.reindex(comm).values

    # RANKED PER LINEAGE, then broadcast. Each of the three components is
    # ranked over the ~2,038 lineages, not over the 10,114 plasmids, so a
    # lineage's position reflects how it compares to other LINEAGES. Only the
    # final to_percentile() step in kleb_scores works per plasmid. Verified:
    # ranking per plasmid instead reproduces 2,939 of 8,965 and no hubs at all.
    lineage = (W_COUNTRIES * _rank01(countries)
               + W_COMPARTMENTS * _rank01(compartments)
               + W_LINEAGE_SIZE * _rank01(size))

    is_hub = (pd.Series(d.index, index=d.index).isin(hub_ids or set())
              .astype(int))
    out["is_hub"] = is_hub
    out["spread_score"] = (W_LINEAGE * lineage.reindex(comm).values
                           + W_HUB * is_hub.values)
    return out
