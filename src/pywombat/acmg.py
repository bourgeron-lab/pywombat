"""ACMG/AMP variant-level evidence annotation.

Computes evidence criteria that need only the variant and the family:
frequency, PP3/BP4 (missense predictor), splice PP3/BP4, BP7,
PM4/BP3 candidates, PVS1 candidates, de novo status, partner variants
(compound het candidates with phase). Each criterion becomes an acmg_* column.
"""

import importlib.resources
import re
from pathlib import Path
from typing import Optional

import polars as pl
import yaml

from pywombat.denovo import _chrom_short, _pos_in_par


_POINTS = {"supporting": 1, "moderate": 2, "strong": 4, "very_strong": 8}

_SPLICE_CANONICAL = {"splice_donor_variant", "splice_acceptor_variant"}

_MISSENSE_CONSEQUENCES = {"missense_variant"}

_SYNONYMOUS_CONSEQUENCES = {"synonymous_variant"}

_INFRAME_CONSEQUENCES = {"inframe_insertion", "inframe_deletion", "stop_lost"}

_INTRONIC_CONSEQUENCES = {"intron_variant"}

# A change of the protein other than loss of function: for these, a low SpliceAI
# score alone is not benign evidence.
_PROTEIN_ALTERING_CONSEQUENCES = (
    _MISSENSE_CONSEQUENCES | _INFRAME_CONSEQUENCES | {"protein_altering_variant"}
)

_NULL_CONSEQUENCES = {
    "frameshift_variant",
    "stop_gained",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "start_lost",
}


def load_ruleset(path_or_name: str | Path) -> dict:
    """Load a ruleset YAML by path or built-in name.

    If *path_or_name* has no path separator and no `.yml`/`.yaml` extension,
    it is looked up in the package's ``rulesets/`` directory.
    """
    p = Path(path_or_name)
    if p.exists():
        with open(p) as f:
            return yaml.safe_load(f)

    stem = str(path_or_name)
    if "/" not in stem and "\\" not in stem:
        if not stem.endswith((".yml", ".yaml")):
            stem += ".yml"
        pkg_dir = Path(__file__).parent / "rulesets"
        candidate = pkg_dir / stem
        if candidate.exists():
            with open(candidate) as f:
                return yaml.safe_load(f)

    raise FileNotFoundError(f"Ruleset not found: {path_or_name}")


def _get_version() -> str:
    try:
        from importlib.metadata import version
        return version("pywombat")
    except Exception:
        return "dev"


def _missing_columns(df: pl.DataFrame, ruleset: dict) -> list[str]:
    """Return annotation columns the ruleset expects but the DataFrame lacks."""
    missing = []
    cols = set(df.columns)

    freq = ruleset.get("frequency", {})
    if freq.get("column") and freq["column"] not in cols:
        missing.append(freq["column"])
    if freq.get("ac_column") and freq["ac_column"] not in cols:
        missing.append(freq["ac_column"])
    if freq.get("an_column") and not _an_sources(cols, freq):
        missing.append(freq["an_column"])

    pred = ruleset.get("predictor", {})
    if pred.get("column") and pred["column"] not in cols:
        missing.append(pred["name"] or pred["column"])

    spl = ruleset.get("splice", {})
    if spl.get("column") and spl["column"] not in cols:
        missing.append(spl["column"])

    if "VEP_Consequence" not in cols:
        missing.append("VEP_Consequence")

    if "LCR" not in cols:
        missing.append("LCR")

    if "VEP_SYMBOL" not in cols:
        missing.append("VEP_SYMBOL")

    if "VEP_LoF" not in cols:
        missing.append("VEP_LoF")

    if "VEP_EXON" not in cols:
        missing.append("VEP_EXON")

    return missing


_AN_SUM_COLUMNS = ["AN_genomes", "AN_exomes"]


def _an_sources(cols, freq_cfg: dict) -> list[str]:
    """Columns the allele number is read from: the joint AN, else its parts.

    gnomAD's joint AN is the genomes' AN plus the exomes' (a missing part counts
    as 0), so a table without ``an_column`` can still give it
    (``an_sum_columns`` in the ruleset; AN_genomes and AN_exomes by default).
    """
    an_col = freq_cfg.get("an_column", "AN_joint")
    if an_col in cols:
        return [an_col]
    return [c for c in freq_cfg.get("an_sum_columns", _AN_SUM_COLUMNS) if c in cols]


def _to_float(value) -> Optional[float]:
    if value is None:
        return None
    try:
        return float(str(value))
    except (ValueError, TypeError):
        return None


def _freq_status(df: pl.DataFrame, ruleset: dict) -> pl.Series:
    """Classify each row as absent, absent_low_coverage, rare, or BA1.

    With no filtering allele frequency above zero:
    - ``rare``: gnomAD counts the allele (AC > 0);
    - ``absent``: no gnomAD record at all, or a record with no allele counted and
      enough alleles looked at. A variant without a record has no allele number:
      it was not seen, and a sites table does not say how well the site was
      covered, so it is taken as absent;
    - ``absent_low_coverage``: a record with no allele counted and too few
      alleles looked at.
    Without any allele number column, a variant gnomAD does not count is ``absent``.
    """
    freq_cfg = ruleset.get("frequency", {})
    freq_col = freq_cfg.get("column", "fafmax_faf95_max_joint")
    ba1_threshold = freq_cfg.get("ba1", 0.05)
    ac_col = freq_cfg.get("ac_column", "AC_joint")
    an_threshold = freq_cfg.get("absent_needs_an", 20000)

    n = df.height
    cols = set(df.columns)

    if freq_col not in cols:
        return pl.Series("acmg_freq", [None] * n, dtype=pl.Utf8)

    freq_val = df[freq_col].cast(pl.Float64, strict=False)

    ac_vals = df[ac_col].to_list() if ac_col in cols else None
    an_sources = _an_sources(cols, freq_cfg)
    an_lists = [df[c].to_list() for c in an_sources]

    result = []
    for i in range(n):
        fv = freq_val[i]

        if fv is not None and fv > ba1_threshold:
            result.append("BA1")
            continue
        if fv is not None and fv != 0.0:
            result.append("rare")
            continue

        ac_v = _to_float(ac_vals[i]) if ac_vals is not None else None
        if ac_v is not None and ac_v > 0:
            result.append("rare")
            continue
        if not an_lists:
            result.append("absent")
            continue

        parts = [_to_float(values[i]) for values in an_lists]
        parts = [v for v in parts if v is not None]
        if not parts:
            # No allele number: no gnomAD record (absent), or, with the count at
            # 0, a record that does not say how many alleles were looked at.
            result.append("absent" if ac_v is None else "absent_low_coverage")
        elif sum(parts) >= an_threshold:
            result.append("absent")
        else:
            result.append("absent_low_coverage")

    return pl.Series("acmg_freq", result, dtype=pl.Utf8)


def _pp3_bp4_missense(df: pl.DataFrame, ruleset: dict) -> pl.Series:
    """PP3/BP4 from the missense predictor (REVEL by default)."""
    pred_cfg = ruleset.get("predictor", {})
    pred_col = pred_cfg.get("column", "REVEL")
    pred_name = pred_cfg.get("name", pred_col)
    pp3_cuts = pred_cfg.get("pp3", {})
    bp4_cuts = pred_cfg.get("bp4", {})

    n = df.height
    cols = set(df.columns)

    if pred_col not in cols or "VEP_Consequence" not in cols:
        return pl.Series("acmg_pp3_bp4", [None] * n, dtype=pl.Utf8)

    score = df[pred_col].cast(pl.Float64, strict=False)
    consequence = df["VEP_Consequence"].cast(pl.Utf8)

    pp3_strong = pp3_cuts.get("strong", 0.932)
    pp3_moderate = pp3_cuts.get("moderate", 0.773)
    pp3_supporting = pp3_cuts.get("supporting", 0.644)
    bp4_supporting = bp4_cuts.get("supporting", 0.290)
    bp4_moderate = bp4_cuts.get("moderate", 0.183)
    bp4_strong = bp4_cuts.get("strong", 0.016)
    bp4_very_strong = bp4_cuts.get("very_strong", 0.003)

    result = []
    for i in range(n):
        csq = consequence[i]
        sv = score[i]

        if csq is None or not _has_consequence(csq, _MISSENSE_CONSEQUENCES):
            result.append(None)
            continue

        if sv is None:
            result.append(None)
            continue

        if sv >= pp3_strong:
            result.append(f"PP3_Strong:{pred_name}={sv}")
        elif sv >= pp3_moderate:
            result.append(f"PP3_Moderate:{pred_name}={sv}")
        elif sv >= pp3_supporting:
            result.append(f"PP3_Supporting:{pred_name}={sv}")
        elif sv <= bp4_very_strong:
            result.append(f"BP4_VeryStrong:{pred_name}={sv}")
        elif sv <= bp4_strong:
            result.append(f"BP4_Strong:{pred_name}={sv}")
        elif sv <= bp4_moderate:
            result.append(f"BP4_Moderate:{pred_name}={sv}")
        elif sv <= bp4_supporting:
            result.append(f"BP4_Supporting:{pred_name}={sv}")
        else:
            result.append(None)

    return pl.Series("acmg_pp3_bp4", result, dtype=pl.Utf8)


def _splice_evidence(df: pl.DataFrame, ruleset: dict) -> pl.Series:
    """Splice PP3/BP4 from SpliceAI.

    Not applied to loss-of-function consequences (canonical ±1/2 splice sites,
    frameshift, stop gained, start lost): they are assessed through PVS1, with
    which PP3 is not combined, and a low SpliceAI score says nothing against them.
    """
    spl_cfg = ruleset.get("splice", {})
    spl_col = spl_cfg.get("column", "SpliceAI_maxDS")
    pp3_min = spl_cfg.get("pp3_min", 0.2)
    bp4_max = spl_cfg.get("bp4_max", 0.1)

    n = df.height
    cols = set(df.columns)

    if spl_col not in cols:
        return pl.Series("acmg_splice", [None] * n, dtype=pl.Utf8)

    score = df[spl_col].cast(pl.Float64, strict=False)

    has_csq = "VEP_Consequence" in cols
    consequence = df["VEP_Consequence"].cast(pl.Utf8) if has_csq else None

    result = []
    for i in range(n):
        sv = score[i]
        if sv is None:
            result.append(None)
            continue

        if has_csq and consequence[i] is not None:
            if _has_consequence(consequence[i], _NULL_CONSEQUENCES):
                result.append(None)
                continue

        if sv >= pp3_min:
            result.append(f"PP3_Supporting:SpliceAI={sv}")
        elif sv <= bp4_max:
            result.append(f"BP4_Supporting:SpliceAI={sv}")
        else:
            result.append(None)

    return pl.Series("acmg_splice", result, dtype=pl.Utf8)


def _bp7(df: pl.DataFrame, ruleset: dict) -> pl.Series:
    """BP7: synonymous or deep intronic with low SpliceAI."""
    spl_cfg = ruleset.get("splice", {})
    spl_col = spl_cfg.get("column", "SpliceAI_maxDS")
    bp4_max = spl_cfg.get("bp4_max", 0.1)
    offsets = spl_cfg.get("bp7_intron_offsets", {})
    donor_offset = offsets.get("donor", 7)
    acceptor_offset = offsets.get("acceptor", -21)

    n = df.height
    cols = set(df.columns)
    has_spl = spl_col in cols
    has_csq = "VEP_Consequence" in cols
    has_hgvsc = "VEP_HGVSc" in cols

    if not has_csq:
        return pl.Series("acmg_bp7", [None] * n, dtype=pl.Utf8)

    consequence = df["VEP_Consequence"].cast(pl.Utf8)
    splice_score = df[spl_col].cast(pl.Float64, strict=False) if has_spl else None
    hgvsc = df["VEP_HGVSc"].cast(pl.Utf8) if has_hgvsc else None

    result = []
    for i in range(n):
        csq = consequence[i]
        if csq is None:
            result.append(None)
            continue

        is_syn = _has_consequence(csq, _SYNONYMOUS_CONSEQUENCES)
        is_intronic = _has_consequence(csq, _INTRONIC_CONSEQUENCES)

        if not is_syn and not is_intronic:
            result.append(None)
            continue

        if has_spl:
            sv = splice_score[i] if splice_score is not None else None
            if sv is not None and sv > bp4_max:
                result.append(None)
                continue
        else:
            result.append(None)
            continue

        if is_syn:
            result.append("BP7")
            continue

        if is_intronic and has_hgvsc:
            offset = _parse_intron_offset(hgvsc[i])
            if offset is not None:
                if offset > 0 and offset >= donor_offset:
                    result.append("BP7")
                elif offset < 0 and offset <= acceptor_offset:
                    result.append("BP7")
                else:
                    result.append(None)
            else:
                result.append(None)
        else:
            result.append(None)

    return pl.Series("acmg_bp7", result, dtype=pl.Utf8)


def _pm4_bp3(df: pl.DataFrame) -> pl.Series:
    """PM4/BP3 candidates from in-frame indels and stop_lost."""
    n = df.height
    cols = set(df.columns)

    if "VEP_Consequence" not in cols:
        return pl.Series("acmg_pm4_bp3", [None] * n, dtype=pl.Utf8)

    consequence = df["VEP_Consequence"].cast(pl.Utf8)
    has_lcr = "LCR" in cols
    lcr = df["LCR"] if has_lcr else None

    result = []
    for i in range(n):
        csq = consequence[i]
        if csq is None:
            result.append(None)
            continue

        if _has_consequence(csq, _INFRAME_CONSEQUENCES):
            if has_lcr and lcr is not None:
                lcr_val = lcr[i]
                if _is_truthy(lcr_val):
                    result.append("BP3_candidate")
                    continue
            result.append("PM4_candidate")
        else:
            result.append(None)

    return pl.Series("acmg_pm4_bp3", result, dtype=pl.Utf8)


def _pvs1(df: pl.DataFrame) -> pl.Series:
    """PVS1 candidates from LOFTEE annotations on null-consequence variants.

    LOFTEE HC without flags → PVS1_candidate; LC, flags, start-loss or
    missing LOFTEE → review with the reason. Exon number appended for
    the decision tree.
    """
    n = df.height
    cols = set(df.columns)

    if "VEP_Consequence" not in cols:
        return pl.Series("acmg_pvs1", [None] * n, dtype=pl.Utf8)

    consequence = df["VEP_Consequence"].cast(pl.Utf8)
    has_lof = "VEP_LoF" in cols
    has_lof_filter = "VEP_LoF_filter" in cols
    has_lof_flags = "VEP_LoF_flags" in cols
    has_exon = "VEP_EXON" in cols

    lof = df["VEP_LoF"].cast(pl.Utf8) if has_lof else None
    lof_filter = df["VEP_LoF_filter"].cast(pl.Utf8) if has_lof_filter else None
    lof_flags = df["VEP_LoF_flags"].cast(pl.Utf8) if has_lof_flags else None
    exon = df["VEP_EXON"].cast(pl.Utf8) if has_exon else None

    result = []
    for i in range(n):
        csq = consequence[i]
        if csq is None:
            result.append(None)
            continue

        if not _has_consequence(csq, _NULL_CONSEQUENCES):
            result.append(None)
            continue

        exon_str = exon[i] if exon is not None else None
        exon_suffix = f":exon={exon_str}" if exon_str and exon_str not in ("", ".") else ""

        if _has_consequence(csq, {"start_lost"}):
            result.append(f"review:start_lost{exon_suffix}")
            continue

        lof_val = lof[i] if lof is not None else None
        if lof_val is None or str(lof_val).strip() in ("", "."):
            result.append(f"review:no_loftee{exon_suffix}")
            continue

        lof_upper = str(lof_val).strip().upper()

        if lof_upper == "HC":
            flags_val = lof_flags[i] if lof_flags is not None else None
            if flags_val and str(flags_val).strip() not in ("", "."):
                result.append(f"review:lof_flags={flags_val}{exon_suffix}")
            else:
                result.append(f"PVS1_candidate{exon_suffix}")
        elif lof_upper == "LC":
            filter_val = lof_filter[i] if lof_filter is not None else None
            reason = f"lof_lc({filter_val})" if filter_val and str(filter_val).strip() not in ("", ".") else "lof_lc"
            result.append(f"review:{reason}{exon_suffix}")
        elif lof_upper == "OS":
            result.append(f"review:lof_os{exon_suffix}")
        else:
            result.append(f"review:lof_unknown={lof_val}{exon_suffix}")

    return pl.Series("acmg_pvs1", result, dtype=pl.Utf8)


def _has_consequence(csq_string: str, target_set: set) -> bool:
    """Check if any consequence in a &-separated list is in the target set."""
    for csq in csq_string.split("&"):
        if csq.strip().lower() in {c.lower() for c in target_set}:
            return True
    return False


def _is_truthy(val) -> bool:
    """Check if a value is truthy (not null, not empty, not '.', not False)."""
    if val is None:
        return False
    if isinstance(val, bool):
        return val
    s = str(val).strip().lower()
    return s not in ("", ".", "false", "0", "none", "null")


def _parse_intron_offset(hgvsc: Optional[str]) -> Optional[int]:
    """Extract the intronic offset from a VEP HGVSc notation.

    E.g. 'ENST00000454634.6:c.123+7A>G' → 7
         'ENST00000454634.6:c.124-21A>G' → -21
    """
    if hgvsc is None:
        return None
    m = re.search(r"[+-]\d+", hgvsc)
    if m:
        try:
            return int(m.group())
        except ValueError:
            return None
    return None


def _in_y_excluded(pos: int, y_excluded_regions: dict) -> bool:
    """Return True if pos falls in any Y excluded region."""
    if not y_excluded_regions:
        return False
    for assembly, regions in y_excluded_regions.items():
        for region_name, region in regions.items():
            start = int(region.get("start"))
            end = int(region.get("end"))
            if start <= pos <= end:
                return True
    return False


def _parent_gt_has_alt(gt: Optional[str]) -> Optional[bool]:
    """Return True if the parent genotype carries an alt allele.

    0/0 → False, 0/1 or 1/1 → True, None or ./. → None.
    """
    if gt is None:
        return None
    gt = str(gt).strip()
    if "." in gt:
        return None
    return gt != "0/0"


def _parent_qc_ok(dp, gq, dp_min: float, gq_min: float) -> Optional[bool]:
    """Return True if parent passes DP/GQ thresholds, None if data missing."""
    if dp is None or gq is None:
        return None
    try:
        dp_v = float(str(dp))
        gq_v = float(str(gq))
    except (ValueError, TypeError):
        return None
    return dp_v >= dp_min and gq_v >= gq_min


def _parent_vaf_ok(vaf, vaf_max: float) -> bool:
    """Return True if parent VAF is below threshold (consistent with reference)."""
    if vaf is None:
        return True
    try:
        vaf_v = float(str(vaf))
    except (ValueError, TypeError):
        return True
    return vaf_v < vaf_max


def _denovo_status(
    df: pl.DataFrame,
    ruleset: dict,
    dnm_config: Optional[dict] = None,
) -> pl.Series:
    """Label each row with its de novo / inheritance status.

    Values: de_novo, inherited_paternal, inherited_maternal, inherited_both,
    not_testable:<reason>, or null (no pedigree).
    """
    cfg = {}
    cfg.update(ruleset.get("de_novo", {}))
    if dnm_config:
        for key in ("parent_dp_min", "parent_gq_min", "parent_vaf_max",
                     "par_regions", "y_excluded_regions"):
            if key in dnm_config:
                cfg[key] = dnm_config[key]

    p_dp = cfg.get("parent_dp_min", 10)
    p_gq = cfg.get("parent_gq_min", 18)
    p_vaf = cfg.get("parent_vaf_max", 0.02)
    par_regions = cfg.get("par_regions", {})
    y_excluded_regions = cfg.get("y_excluded_regions", {})

    n = df.height
    cols = set(df.columns)

    parent_cols = {"father_gt", "mother_gt", "father_dp", "mother_dp",
                   "father_gq", "mother_gq", "father_vaf", "mother_vaf"}
    if not parent_cols.issubset(cols):
        return pl.Series("acmg_denovo", [None] * n, dtype=pl.Utf8)

    father_col = "father" if "father" in cols else "father_id" if "father_id" in cols else None
    mother_col = "mother" if "mother" in cols else "mother_id" if "mother_id" in cols else None
    has_sex = "sex" in cols
    has_chrom = "#CHROM" in cols
    has_pos = "POS" in cols

    father_id = df[father_col].cast(pl.Utf8) if father_col else None
    mother_id = df[mother_col].cast(pl.Utf8) if mother_col else None
    chrom_s = df["#CHROM"].cast(pl.Utf8) if has_chrom else None
    pos_s = df["POS"] if has_pos else None
    sex_s = df["sex"].cast(pl.Utf8) if has_sex else None
    f_gt = df["father_gt"].cast(pl.Utf8)
    m_gt = df["mother_gt"].cast(pl.Utf8)
    f_dp = df["father_dp"]
    m_dp = df["mother_dp"]
    f_gq = df["father_gq"]
    m_gq = df["mother_gq"]
    f_vaf = df["father_vaf"].cast(pl.Float64, strict=False)
    m_vaf = df["mother_vaf"].cast(pl.Float64, strict=False)

    result = []
    for i in range(n):
        fid = father_id[i] if father_id is not None else None
        mid = mother_id[i] if mother_id is not None else None

        if fid is None and mid is None:
            result.append("not_testable:no_parents")
            continue

        chrom_raw = chrom_s[i] if chrom_s is not None else None
        cs = _chrom_short(chrom_raw).upper() if chrom_raw else ""
        pos_val = pos_s[i] if pos_s is not None else None
        sex_val = sex_s[i] if sex_s is not None else None
        sex_norm = str(sex_val).strip().upper() if sex_val is not None else ""

        if cs == "Y" and pos_val is not None:
            if _in_y_excluded(int(pos_val), y_excluded_regions):
                result.append("not_testable:y_excluded")
                continue

        in_par = False
        if cs in ("X", "Y") and pos_val is not None:
            in_par = _pos_in_par(chrom_raw, int(pos_val), par_regions)

        is_male = sex_norm in ("1", "M")
        is_x_hemi = cs == "X" and is_male and not in_par
        is_y = cs == "Y"

        test_father = not is_x_hemi
        test_mother = not is_y

        father_has_alt = _parent_gt_has_alt(f_gt[i])
        mother_has_alt = _parent_gt_has_alt(m_gt[i])

        if test_father and fid is not None:
            f_qc = _parent_qc_ok(f_dp[i], f_gq[i], p_dp, p_gq)
            if f_qc is None:
                result.append("not_testable:parent_qc")
                continue
            if not f_qc:
                result.append("not_testable:parent_qc")
                continue
            if father_has_alt is None:
                result.append("not_testable:parent_gt")
                continue
        elif test_father and fid is None:
            result.append("not_testable:no_father")
            continue

        if test_mother and mid is not None:
            m_qc = _parent_qc_ok(m_dp[i], m_gq[i], p_dp, p_gq)
            if m_qc is None:
                result.append("not_testable:parent_qc")
                continue
            if not m_qc:
                result.append("not_testable:parent_qc")
                continue
            if mother_has_alt is None:
                result.append("not_testable:parent_gt")
                continue
        elif test_mother and mid is None:
            result.append("not_testable:no_mother")
            continue

        f_alt = father_has_alt if test_father else None
        m_alt = mother_has_alt if test_mother else None

        if f_alt and m_alt:
            result.append("inherited_both")
        elif f_alt:
            result.append("inherited_paternal")
        elif m_alt:
            result.append("inherited_maternal")
        else:
            f_vaf_ok = _parent_vaf_ok(f_vaf[i], p_vaf) if test_father else True
            m_vaf_ok = _parent_vaf_ok(m_vaf[i], p_vaf) if test_mother else True
            if f_vaf_ok and m_vaf_ok:
                result.append("de_novo")
            else:
                result.append("not_testable:parent_vaf")

    return pl.Series("acmg_denovo", result, dtype=pl.Utf8)


_ORIGIN_OF_INHERITED = {
    "inherited_paternal": "paternal",
    "inherited_maternal": "maternal",
}

_PARTNER_DEFAULTS = {
    "impacts": ["HIGH", "MODERATE"],
    "clinvar": True,
    "sample_dp_min": 10,
    "sample_gq_min": 19,
}

# ClinVar significance holding (likely_)pathogenic as a term of its own, which
# "conflicting_classifications_of_pathogenicity" does not.
_CLINVAR_PATHOGENIC = r"(?i)(^|[&,/|;])(likely_)?pathogenic"

_VARIANT_COLS = ["#CHROM", "POS", "REF", "ALT"]


def _haplotype(status: Optional[str], origin: Optional[str]) -> Optional[str]:
    """Return the parental haplotype a variant sits on, when it is known.

    An inherited variant is on the haplotype of the parent who gave it. A de novo
    variant is on either one: only a parent of origin (``paternal``/``maternal``,
    from read-backed phasing) says which.
    """
    if status in _ORIGIN_OF_INHERITED:
        return _ORIGIN_OF_INHERITED[status]
    if status == "de_novo" and origin is not None:
        o = str(origin).strip().lower()
        if o in ("paternal", "maternal"):
            return o
    return None


def _phase_pair(
    denovo_a: Optional[str],
    denovo_b: Optional[str],
    origin_a: Optional[str] = None,
    origin_b: Optional[str] = None,
) -> str:
    """Determine phase between two variants from their inheritance status.

    Returns 'trans', 'cis', or 'unknown'. A de novo variant paired with an
    inherited one (or with another de novo) is 'unknown' unless its parent of
    origin is given: it arises on either parental haplotype.
    """
    hap_a = _haplotype(denovo_a, origin_a)
    hap_b = _haplotype(denovo_b, origin_b)
    if hap_a is None or hap_b is None:
        return "unknown"
    return "cis" if hap_a == hap_b else "trans"


def _gene_column(table_cols, family_cols=None) -> Optional[str]:
    """The column partners are grouped by: the Ensembl gene ID when every source has it."""
    for col in ("VEP_Gene", "VEP_SYMBOL"):
        if col in table_cols and (family_cols is None or col in family_cols):
            return col
    return None


def _usable_gene(value) -> bool:
    return value is not None and str(value) not in ("", ".")


def partner_candidates(
    family_parquet: Path,
    table_df: pl.DataFrame,
    ruleset: dict,
    pedigree_df: Optional[pl.DataFrame] = None,
    dnm_config: Optional[dict] = None,
) -> Optional[pl.DataFrame]:
    """Collect the variants of the family Parquet that can be a partner of a table row.

    The table holds what one filter config kept, so a second hit that another
    config keeps, or that no config keeps, is not in it. The family Parquet holds
    every rare variant: this reads, for the genes and samples of the table, the
    variants the sample carries that could matter in a recessive pair
    (ruleset ``partners`` block; by default HIGH or MODERATE impact, a SpliceAI
    score at the ruleset's PP3 cut-off, or a ClinVar (likely) pathogenic record),
    and labels each with its frequency and inheritance status.

    Returns one row per sample, gene and variant with ``sample``, the gene column,
    the variant columns, ``acmg_freq`` and ``acmg_denovo``; or None when the
    Parquet or the table lacks the columns needed.
    """
    from pywombat.formatting import format_bcftools_tsv_minimal

    table_cols = set(table_df.columns)
    if "sample" not in table_cols or not set(_VARIANT_COLS).issubset(table_cols):
        return None

    lazy = pl.scan_parquet(family_parquet)
    family_cols = lazy.collect_schema().names()
    family_set = set(family_cols)
    if not set(_VARIANT_COLS).issubset(family_set):
        return None
    gene_col = _gene_column(table_cols, family_set)
    if gene_col is None:
        return None

    genes = [
        g for g in table_df[gene_col].cast(pl.Utf8).unique().to_list() if _usable_gene(g)
    ]
    samples = [s for s in table_df["sample"].cast(pl.Utf8).unique().to_list() if s is not None]
    if not genes or not samples:
        return None

    cfg = dict(_PARTNER_DEFAULTS)
    cfg.update(ruleset.get("partners", {}) or {})
    splice_cfg = ruleset.get("splice", {})
    splice_col = splice_cfg.get("column", "SpliceAI_maxDS")
    splice_min = cfg.get("splice_min", splice_cfg.get("pp3_min", 0.2))

    lazy = lazy.filter(pl.col(gene_col).cast(pl.Utf8).is_in(genes))

    universe = []
    if cfg.get("impacts") and "VEP_IMPACT" in family_set:
        universe.append(pl.col("VEP_IMPACT").cast(pl.Utf8).is_in(list(cfg["impacts"])))
    if splice_min is not None and splice_col in family_set:
        universe.append(
            pl.col(splice_col).cast(pl.Float64, strict=False).fill_null(-1.0) >= float(splice_min)
        )
    if cfg.get("clinvar") and "VEP_CLIN_SIG" in family_set:
        universe.append(
            pl.col("VEP_CLIN_SIG").cast(pl.Utf8).fill_null("").str.contains(_CLINVAR_PATHOGENIC)
        )
    if universe:
        keep = universe[0]
        for expr in universe[1:]:
            keep = keep | expr
        lazy = lazy.filter(keep)

    freq_cfg = ruleset.get("frequency", {})
    freq_cols = [
        freq_cfg.get("column", "fafmax_faf95_max_joint"),
        freq_cfg.get("ac_column", "AC_joint"),
        freq_cfg.get("an_column", "AN_joint"),
    ]
    sample_cols = [
        c for c in family_cols
        if ":" in c and not c.startswith(("VEP_", "AF", "AC"))
    ]
    if not sample_cols:
        return None
    keep_cols = _VARIANT_COLS + [gene_col] + [c for c in freq_cols if c in family_set]
    wide = lazy.select(keep_cols + sample_cols).unique().collect()
    if wide.height == 0:
        return None

    melted = format_bcftools_tsv_minimal(wide, pedigree_df)
    melted = melted.filter(
        pl.col("sample").cast(pl.Utf8).is_in(samples)
        & pl.col("sample_gt").cast(pl.Utf8).fill_null("").str.contains("1")
        & (pl.col("sample_dp").cast(pl.Float64, strict=False).fill_null(0.0)
           >= float(cfg.get("sample_dp_min", 0)))
        & (pl.col("sample_gq").cast(pl.Float64, strict=False).fill_null(0.0)
           >= float(cfg.get("sample_gq_min", 0)))
    )
    if melted.height == 0:
        return None

    melted = melted.with_columns([
        _freq_status(melted, ruleset),
        _denovo_status(melted, ruleset, dnm_config),
    ])
    return (
        melted.select(["sample", gene_col] + _VARIANT_COLS + ["acmg_freq", "acmg_denovo"])
        .unique(subset=["sample", gene_col] + _VARIANT_COLS, keep="first")
        .sort(["#CHROM", "POS", "REF", "ALT"])
    )


def _find_partners(
    df: pl.DataFrame, candidates: Optional[pl.DataFrame] = None
) -> pl.Series:
    """Find partner variants in the same gene for compound heterozygosity.

    A partner is another variant of the same gene in the same sample. The pool is
    the table's own rows plus ``candidates`` (from :func:`partner_candidates`,
    the family Parquet), so a partner need not have passed the table's filter.
    Phase comes from the inheritance status; an optional ``denovo_origin`` column
    of the table (``paternal``/``maternal``) phases its de novo variants.
    BA1 variants are excluded as partners.
    """
    n = df.height
    cols = set(df.columns)

    gene_col = _gene_column(
        cols, set(candidates.columns) if candidates is not None else None
    )
    required = {"sample", "#CHROM", "POS", "REF", "ALT"}
    if gene_col is None or not required.issubset(cols):
        return pl.Series("acmg_partners", [None] * n, dtype=pl.Utf8)

    def _column(frame: pl.DataFrame, name: str) -> list:
        if name not in frame.columns:
            return [None] * frame.height
        return frame[name].cast(pl.Utf8).to_list()

    def _variants(frame: pl.DataFrame) -> list:
        return list(zip(*(_column(frame, c) for c in _VARIANT_COLS)))

    gene = _column(df, gene_col)
    sample = _column(df, "sample")
    variant = _variants(df)
    denovo = _column(df, "acmg_denovo")
    freq = _column(df, "acmg_freq")
    origin = _column(df, "denovo_origin")

    # (gene, sample) -> {variant: (status, freq)}; the table's rows first, since
    # they carry the status the row itself shows.
    pool: dict[tuple, dict[tuple, tuple]] = {}
    origins: dict[tuple, str] = {}
    for i in range(n):
        if not _usable_gene(gene[i]):
            continue
        pool.setdefault((gene[i], sample[i]), {}).setdefault(variant[i], (denovo[i], freq[i]))
        if origin[i] is not None:
            origins[(sample[i], variant[i])] = origin[i]

    if candidates is not None and candidates.height:
        c_gene = _column(candidates, gene_col)
        c_sample = _column(candidates, "sample")
        c_variant = _variants(candidates)
        c_denovo = _column(candidates, "acmg_denovo")
        c_freq = _column(candidates, "acmg_freq")
        for j in range(candidates.height):
            key = (c_gene[j], c_sample[j])
            if key in pool:
                pool[key].setdefault(c_variant[j], (c_denovo[j], c_freq[j]))

    def _order(v: tuple):
        try:
            return (v[0], int(v[1]), v[2], v[3])
        except (TypeError, ValueError):
            return (v[0], 0, v[2], v[3])

    result: list[Optional[str]] = [None] * n
    for i in range(n):
        if not _usable_gene(gene[i]):
            continue
        partners = []
        others = pool.get((gene[i], sample[i]), {})
        for other in sorted(others, key=_order):
            if other == variant[i]:
                continue
            other_status, other_freq = others[other]
            if other_freq == "BA1":
                continue
            phase = _phase_pair(
                denovo[i], other_status,
                origins.get((sample[i], variant[i])),
                origins.get((sample[i], other)),
            )
            partners.append(f"{other[0]}:{other[1]}:{other[2]}:{other[3]}({phase})")
        result[i] = ";".join(partners) if partners else None

    return pl.Series("acmg_partners", result, dtype=pl.Utf8)


def _resolve_criteria(row: dict, points_map: dict) -> tuple[list[str], int]:
    """Combine individual acmg_* columns into criteria list and point sum.

    PP3 and BP4 are one criterion pair and never fire together:
    - PP3 fires once, at the stronger of missense and splice, when either
      mechanism is predicted damaging.
    - BP4 fires only without a PP3. On a variant that changes the protein
      (missense, in-frame, stop-lost) it comes from the missense predictor alone:
      the absence of a splice effect is not evidence against such a variant.
      Elsewhere (synonymous, intronic, non-coding) it comes from SpliceAI.
    """
    criteria = []
    total = 0

    # Frequency: not scored here (PM2/BS1 need mode of inheritance)
    # but BA1 is standalone
    freq = row.get("acmg_freq")
    if freq == "BA1":
        criteria.append("BA1")
        total -= points_map.get("very_strong", 8)

    # PP3/BP4: resolve once-rule across missense and splice
    pp3_bp4 = row.get("acmg_pp3_bp4")
    splice = row.get("acmg_splice")

    missense_criterion = _extract_criterion(pp3_bp4)
    splice_criterion = _extract_criterion(splice)

    pp3_entries = []
    bp4_entries = []

    for crit in [missense_criterion, splice_criterion]:
        if crit is None:
            continue
        name, strength = crit
        if name == "PP3":
            pp3_entries.append((strength, crit))
        elif name == "BP4":
            bp4_entries.append((strength, crit))

    if pp3_entries:
        best = max(pp3_entries, key=lambda x: points_map.get(x[0], 0))
        strength = best[0]
        criteria.append(f"PP3_{_capitalize_strength(strength)}")
        total += points_map.get(strength, 0)

    consequence = row.get("VEP_Consequence")
    protein_altering = consequence is not None and _has_consequence(
        consequence, _PROTEIN_ALTERING_CONSEQUENCES
    )
    if pp3_entries:
        bp4_entries = []
    elif protein_altering:
        bp4_entries = [
            (strength, crit) for strength, crit in bp4_entries if crit is missense_criterion
        ]

    if bp4_entries:
        best = max(bp4_entries, key=lambda x: points_map.get(x[0], 0))
        strength = best[0]
        criteria.append(f"BP4_{_capitalize_strength(strength)}")
        total -= points_map.get(strength, 0)

    # BP7
    bp7 = row.get("acmg_bp7")
    if bp7 == "BP7":
        criteria.append("BP7")
        total -= points_map.get("supporting", 1)

    # PM4/BP3
    pm4_bp3 = row.get("acmg_pm4_bp3")
    if pm4_bp3 == "PM4_candidate":
        criteria.append("PM4_candidate")
    elif pm4_bp3 == "BP3_candidate":
        criteria.append("BP3_candidate")

    # PVS1 (not scored — genetics-viz gates on the LoF mechanism)
    pvs1 = row.get("acmg_pvs1")
    if pvs1 is not None and pvs1.startswith("PVS1_candidate"):
        criteria.append("PVS1_candidate")

    # De novo (not scored — genetics-viz determines PS2/PM6)
    denovo = row.get("acmg_denovo")
    if denovo == "de_novo":
        criteria.append("de_novo")

    return criteria, total


def _extract_criterion(value: Optional[str]) -> Optional[tuple[str, str]]:
    """Parse 'PP3_Moderate:REVEL=0.81' → ('PP3', 'moderate')."""
    if value is None:
        return None
    m = re.match(r"(PP3|BP4)_(\w+)", value)
    if m:
        return (m.group(1), m.group(2).lower())
    return None


def _capitalize_strength(s: str) -> str:
    if s == "very_strong":
        return "VeryStrong"
    return s.capitalize()


def annotate_acmg(
    df: pl.DataFrame,
    ruleset: dict,
    dnm_config: Optional[dict] = None,
    family_parquet: Optional[Path] = None,
    pedigree_df: Optional[pl.DataFrame] = None,
) -> pl.DataFrame:
    """Add ACMG evidence columns to a filtered DataFrame.

    Args:
        df: Filtered variant DataFrame (one row per variant×sample)
        ruleset: Parsed ruleset dict (from load_ruleset)
        dnm_config: Optional DNM filter config (for PAR/Y regions and thresholds)
        family_parquet: Optional prepared family Parquet. With it, phase partners
            are looked up among every rare variant of the family, not only among
            the rows of ``df``.
        pedigree_df: Optional pedigree (read_pedigree), for the partners' phase

    Returns:
        DataFrame with acmg_* columns appended
    """
    ruleset_name = ruleset.get("name", "unknown")
    version = _get_version()
    points_map = ruleset.get("points", _POINTS)

    missing = _missing_columns(df, ruleset)

    # Compute each criterion
    freq_series = _freq_status(df, ruleset)
    pp3_bp4_series = _pp3_bp4_missense(df, ruleset)
    splice_series = _splice_evidence(df, ruleset)
    bp7_series = _bp7(df, ruleset)
    pm4_bp3_series = _pm4_bp3(df)
    pvs1_series = _pvs1(df)
    denovo_series = _denovo_status(df, ruleset, dnm_config)

    df = df.with_columns([
        freq_series,
        pp3_bp4_series,
        splice_series,
        bp7_series,
        pm4_bp3_series,
        pvs1_series,
        denovo_series,
    ])

    candidates = None
    if family_parquet is not None:
        candidates = partner_candidates(
            family_parquet, df, ruleset, pedigree_df=pedigree_df, dnm_config=dnm_config
        )
    partners_series = _find_partners(df, candidates)
    df = df.with_columns([partners_series])

    # Resolve criteria and points per row
    criteria_list = []
    points_list = []
    consequence_col = (
        df["VEP_Consequence"].cast(pl.Utf8) if "VEP_Consequence" in df.columns else None
    )

    for i in range(df.height):
        row = {
            "acmg_freq": df["acmg_freq"][i],
            "acmg_pp3_bp4": df["acmg_pp3_bp4"][i],
            "acmg_splice": df["acmg_splice"][i],
            "acmg_bp7": df["acmg_bp7"][i],
            "acmg_pm4_bp3": df["acmg_pm4_bp3"][i],
            "acmg_pvs1": df["acmg_pvs1"][i],
            "acmg_denovo": df["acmg_denovo"][i],
            "VEP_Consequence": consequence_col[i] if consequence_col is not None else None,
        }
        crit, pts = _resolve_criteria(row, points_map)
        criteria_list.append(";".join(crit) if crit else None)
        points_list.append(pts if pts != 0 else None)

    missing_str = ",".join(missing) if missing else None

    df = df.with_columns([
        pl.lit(f"{ruleset_name}/pywombat-{version}").alias("acmg_ruleset"),
        pl.Series("acmg_criteria", criteria_list, dtype=pl.Utf8),
        pl.Series("acmg_points_auto", points_list, dtype=pl.Int32),
        pl.lit(missing_str).alias("acmg_missing"),
    ])

    return df
