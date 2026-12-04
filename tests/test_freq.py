"""Tests for the cohort-frequency reader (pywombat.freq, wombat filter --freq, wombat freq).

The fixture under tests/freq/ is synthetic and was built by ghfc-ngs's freq_tables
(tests/freq/build_fixture.py): cohort C (v1: FAMA; v2: FAMA and FAMB, current), cohort C_noA
(FAMB alone, no current file), the shares of FAMA and FAMB, and the family tables of FAMA, FAMB
and FAMC (in no accumulator).
"""

import json
import shutil
from pathlib import Path

import polars as pl
import pytest
from click.testing import CliRunner

from pywombat.cli import cli
from pywombat.expression import parse_impact_filter_expression
from pywombat.formatting import format_expand_annotations
from pywombat.freq import (
    DEFAULT_COLUMNS,
    OUTSIDE_COLUMNS,
    FreqAnnotator,
    FreqError,
    FreqVersion,
    expression_uses_freq,
    freq_options,
    resolve_version,
)

FIXTURE = Path(__file__).parent / "freq"
DATA = FIXTURE / "data"
C = DATA / "cohorts" / "C" / "freq" / "L"
C_NOA = DATA / "cohorts" / "C_noA" / "freq" / "L"
TABLES = FIXTURE / "tables"
KEY = ["#CHROM", "POS", "REF", "ALT"]


def table(fid: str) -> pl.DataFrame:
    return pl.read_csv(TABLES / f"{fid}.rare.annotated.tsv", separator="\t")


def rows_by_key(df: pl.DataFrame) -> dict:
    return {(r["#CHROM"], r["POS"], r["REF"], r["ALT"]): r for r in df.iter_rows(named=True)}


def sites(version_dir: Path) -> dict:
    return {(r["chrom"], r["pos"], r["ref"], r["alt"]): r
            for r in pl.read_parquet(version_dir / "sites.parquet").iter_rows(named=True)}


# --- finding a version ----------------------------------------------------------------------------

def test_label_dir_follows_current():
    assert resolve_version(C) == C / "v2"


def test_version_dir_pins_it():
    assert resolve_version(C / "v1") == C / "v1"
    assert FreqVersion(C / "v1").version == 1


def test_without_current_the_highest_complete_version(tmp_path):
    assert resolve_version(C_NOA) == C_NOA / "v1"
    label = tmp_path / "L"
    shutil.copytree(C, label)
    (label / "current").unlink()
    (label / "v3").mkdir()  # a copy a killed run left: no freq.json
    assert resolve_version(label) == label / "v2"


def test_incomplete_or_missing_versions_are_errors(tmp_path):
    label = tmp_path / "L"
    shutil.copytree(C, label)
    (label / "v3").mkdir()
    with pytest.raises(FreqError, match="incomplete"):
        resolve_version(label / "v3")
    (label / "current").write_text("v3\n")
    with pytest.raises(FreqError, match="not a complete version"):
        resolve_version(label)
    with pytest.raises(FreqError, match="neither a version"):
        resolve_version(tmp_path)
    with pytest.raises(FreqError, match="no such directory"):
        resolve_version(tmp_path / "nowhere")


def test_another_format_is_refused(tmp_path):
    v = tmp_path / "v1"
    shutil.copytree(C / "v1", v)
    info = json.loads((v / "freq.json").read_text())
    info["format"] = 3
    (v / "freq.json").write_text(json.dumps(info))
    with pytest.raises(FreqError, match="format 3"):
        FreqVersion(v)


def test_data_dir_and_identity():
    v = FreqVersion(C)
    assert v.data_dir == DATA.resolve()
    assert (v.cohort, v.label, v.version) == ("C", "L", 2)
    assert v.min_gq == 20 and v.min_dp == 10


# --- the AN arrays --------------------------------------------------------------------------------

def test_an_at_matches_freq_tables_lookup():
    v = FreqVersion(C)
    expected = pl.read_csv(FIXTURE / "lookup.tsv", separator="\t")
    checked = 0
    for (stratum, chrom), sub in expected.group_by(["stratum", "chrom"], maintain_order=True):
        pos = sub["pos"].to_list()
        prefix = "" if stratum == "." else f"{stratum}."
        assert v.an_at(chrom, pos, prefix + "all") == sub["an"].to_list(), (stratum, chrom)
        assert v.an_at(chrom, pos, prefix + "founders") == sub["f_an"].to_list(), (stratum, chrom)
        checked += len(pos)
    assert checked == expected.height > 100


def test_an_at_empty_set_and_other_contigs():
    v = FreqVersion(C)
    # Nobody is AMR in this cohort: an empty frame list reads as zeros
    assert v.index["chr1"]["anc_amr.all"] == []
    assert v.an_at("chr1", [100, 500], "anc_amr.all") == [0, 0]
    assert v.an_at("chrY", [2000]) == [None]
    with pytest.raises(FreqError, match="no AN array"):
        v.an_at("chr1", [100], "anc_xyz.all")


def test_column_names_split_into_sets():
    v = FreqVersion(C)
    assert v.split_column("ac") == ("", "ac")
    assert v.split_column("f_af") == ("f_", "af")
    assert v.split_column("anc_eur_f_n_hom") == ("anc_eur_f_", "n_hom")
    assert v.split_column("plat_novaseq_6000_an") == ("plat_novaseq_6000_", "an")
    assert v.split_column("f_grpmax_af") == ("f_", "grpmax_af")
    assert [v.an_set(p) for p in ("", "f_", "anc_eur_", "anc_eur_f_", "plat_other_f_")] == [
        "all", "founders", "anc_eur.all", "anc_eur.founders", "plat_other.founders"]


# --- annotating a family table --------------------------------------------------------------------

def test_sites_are_joined_as_they_are():
    s2 = sites(C / "v2")
    extra = ["n_hom", "f_n_hemi", "anc_afr_ac", "anc_afr_f_af"]
    out = FreqAnnotator(FreqVersion(C), columns=extra, outside_family=False).annotate(table("FAMB"))
    assert out.columns[-len(DEFAULT_COLUMNS) - len(extra):] == [f"freq_{c}" for c in DEFAULT_COLUMNS + extra]
    for key, r in rows_by_key(out).items():
        site = s2.get(key)
        if site is None:
            continue
        for c in DEFAULT_COLUMNS + extra:
            assert r[f"freq_{c}"] == site[c], (key, c)
    assert out.height == table("FAMB").height
    assert out.select(KEY).equals(table("FAMB").select(KEY))


def test_variant_with_no_site_gets_its_an_from_the_arrays():
    out = rows_by_key(FreqAnnotator(FreqVersion(C), outside_family=False).annotate(table("FAMA")))
    # chr1:300: F1's genotype has GQ 10, so no counted ALT and no site; the array gives 10
    # alleles (8 founders), less FAMA's an_fix (F1 in his mask but not called: 2)
    r = out["chr1", 300, "T", "C"]
    assert (r["freq_ac"], r["freq_an"], r["freq_af"], r["freq_n_families"]) == (0, 8, 0.0, 0)
    assert (r["freq_f_ac"], r["freq_f_an"], r["freq_f_af"]) == (0, 6, 0.0)
    assert (r["freq_grpmax"], r["freq_grpmax_af"], r["freq_f_grpmax"], r["freq_f_grpmax_af"]) == (
        None, 0.0, None, 0.0)


def test_family_in_no_accumulator():
    a = FreqAnnotator(FreqVersion(C))
    out = rows_by_key(a.annotate(table("FAMC")))
    private = out["chr1", 700, "C", "A"]
    assert (private["freq_ac"], private["freq_an"], private["freq_f_an"]) == (0, 10, 8)
    # Out of every mask: AN 0, so no AF and no group maximum AF
    none = out["chr1", 4500, "T", "G"]
    assert (none["freq_an"], none["freq_af"], none["freq_grpmax_af"]) == (0, None, None)
    shared = out["chr1", 100, "A", "G"]
    assert (shared["freq_ac"], shared["freq_an"], shared["freq_n_families"]) == (3, 10, 2)
    # Not counted: nothing to subtract
    for r in out.values():
        for c in OUTSIDE_COLUMNS:
            assert r[f"freq_{c}"] == r[f"freq_{c[3:]}"]
    s = a.summary()
    assert (s["family"], s["family_in_version"]) == (None, False)


def test_variants_the_accumulators_do_not_count_are_null():
    out = rows_by_key(FreqAnnotator(FreqVersion(C)).annotate(table("FAMA")))
    for key in (("chrY", 2000, "A", "T"), ("chr2", 900, "T", "A,C")):
        assert all(out[key][f"freq_{c}"] is None for c in DEFAULT_COLUMNS + OUTSIDE_COLUMNS), key


@pytest.mark.parametrize("fid, without", [("FAMA", C_NOA / "v1"), ("FAMB", C / "v1")])
def test_outside_the_family_equals_the_cohort_without_it(fid, without):
    """freq_ex_* of a family in C v2 = freq_* of the same cohort built without that family."""
    a = FreqAnnotator(FreqVersion(C))
    got = rows_by_key(a.annotate(table(fid)))
    ref = rows_by_key(FreqAnnotator(FreqVersion(without), outside_family=False).annotate(table(fid)))
    for key, r in got.items():
        for p in ("", "f_"):
            for c in ("ac", "an", "af", "n_families"):
                assert r[f"freq_ex_{p}{c}"] == ref[key][f"freq_{p}{c}"], (fid, key, p + c)
    s = a.summary()
    assert (s["family"], s["family_found"], s["family_in_version"]) == (fid, "from the samples", True)
    assert s["share"].startswith(f"{fid}.L.counts.")
    assert s["keys_where_genotypes_disagree_with_share"] == 0
    assert s["members_missing_from_table"] == []


def test_family_given_and_ambiguous_tables():
    a = FreqAnnotator(FreqVersion(C), family="FAMB")
    a.annotate(table("FAMB"))
    assert a.summary()["family_found"] == "given"
    # A table with samples of two counted families
    mixed = table("FAMA").with_columns(pl.col("F1:GT:F1:DP:F1:GQ:F1:AD").alias("S1:GT:S1:DP:S1:GQ:S1:AD"))
    with pytest.raises(FreqError, match="several families"):
        FreqAnnotator(FreqVersion(C)).annotate(mixed)
    # Named, the family's members are the manifest's: S1 is not one of FAMA's
    FreqAnnotator(FreqVersion(C), family="FAMA").annotate(mixed)


def test_missing_share_is_an_error(tmp_path):
    data = tmp_path / "data"
    shutil.copytree(DATA, data)
    for f in (data / "families" / "A" / "M" / "FAMA" / "freq").glob("FAMA.L.counts.*"):
        f.unlink()
    with pytest.raises(FreqError, match="share of FAMA"):
        FreqAnnotator(FreqVersion(data / "cohorts" / "C" / "freq" / "L")).annotate(table("FAMA"))


def test_a_member_missing_from_the_table_is_reported():
    a = FreqAnnotator(FreqVersion(C))
    a.annotate(table("FAMA").drop("M1:GT:M1:DP:M1:GQ:M1:AD"))
    s = a.summary()
    assert s["members_missing_from_table"] == ["M1"]


def test_strata_and_options():
    v = FreqVersion(C)
    a = FreqAnnotator(v, strata=["anc_afr"], columns=["freq_n_hom"])
    assert "freq_anc_afr_f_n_families" in a.output_columns and "freq_n_hom" in a.output_columns
    with pytest.raises(FreqError, match="unknown stratum"):
        FreqAnnotator(v, strata=["anc_xyz"])
    with pytest.raises(FreqError, match="no column"):
        FreqAnnotator(v, columns=["nope"])
    assert freq_options({"freq": {"columns": "n_hom", "outside_family": False}}) == {
        "columns": ["n_hom"], "strata": [], "outside_family": False}
    assert freq_options(None) == {"columns": [], "strata": [], "outside_family": True}
    with pytest.raises(FreqError, match="unknown key"):
        freq_options({"freq": {"path": "/data"}})


def test_existing_freq_columns_are_not_overwritten():
    t = table("FAMA").with_columns(pl.lit(1).alias("freq_ac"))
    with pytest.raises(FreqError, match="already has"):
        FreqAnnotator(FreqVersion(C)).annotate(t)


# --- expressions ----------------------------------------------------------------------------------

def test_expression_uses_freq():
    assert expression_uses_freq("VEP_IMPACT = HIGH & freq_af <= 0.01")
    assert expression_uses_freq("(freq_ex_n_families<=1)")
    assert not expression_uses_freq("VEP_IMPACT = HIGH & gnomad_freq_af < 0.1")
    assert not expression_uses_freq(None)


def test_relaxed_expression_keeps_a_superset_and_two_passes_equal_one():
    raw = format_expand_annotations(table("FAMA"))  # INFO into columns, as wombat prepare does
    annotated = FreqAnnotator(FreqVersion(C)).annotate(raw)
    expressions = [
        "VEP_IMPACT = HIGH & (freq_f_af = null | freq_f_af <= 0.2) & freq_ex_n_families <= 0",
        "freq_ac > 2 | VEP_IMPACT = MODERATE",
        "(freq_grpmax_af != null & freq_grpmax_af < 0.6) & (is_snv | freq_n_families = 1)",
    ]
    for e in expressions:
        relaxed = raw.filter(parse_impact_filter_expression(e, raw, relax_prefix="freq_"))
        full = annotated.filter(parse_impact_filter_expression(e, annotated))
        assert set(full.select(KEY).rows()) <= set(relaxed.select(KEY).rows()), e
        two_pass = FreqAnnotator(FreqVersion(C)).annotate(relaxed)
        two_pass = two_pass.filter(parse_impact_filter_expression(e, two_pass))
        assert two_pass.select(KEY).rows() == full.select(KEY).rows(), e


# --- the CLI --------------------------------------------------------------------------------------

@pytest.fixture
def fama_parquet(tmp_path):
    out = tmp_path / "FAMA.parquet"
    result = CliRunner().invoke(cli, ["prepare", str(TABLES / "FAMA.rare.annotated.tsv"), "-o", str(out)])
    assert result.exit_code == 0, result.output
    return out


def write_config(tmp_path, text):
    path = tmp_path / "cfg.yml"
    path.write_text(text)
    return path


CONFIG = """
quality:
  sample_dp_min: 10
  sample_gq_min: 19
expression: >
  VEP_IMPACT = HIGH &
  (freq_f_af = null | freq_f_af <= 0.3) &
  freq_ex_n_families <= 1
freq:
  columns: [n_hom]
"""

EXPECTED_HIGH = [("chr1", 100, "A", "G"), ("chr1", 200, "G", "A"), ("chr1", 3500, "C", "G")]


def test_filter_with_freq(tmp_path, fama_parquet):
    cfg = write_config(tmp_path, CONFIG)
    out = tmp_path / "out"
    result = CliRunner().invoke(cli, ["filter", str(fama_parquet), "-F", str(cfg), "--freq", str(C), "-o", str(out)])
    assert result.exit_code == 0, result.output
    df = pl.read_csv(f"{out}.tsv", separator="\t")
    assert {"freq_ac", "freq_ex_n_families", "freq_n_hom", "sample", "sample_gt"} <= set(df.columns)
    # HIGH rows: chr1:100 (founders' AF 0.25), 200 (0.125), 3500 (0.17) pass; chrX:2900000 has
    # 0.5; chrY and the multi-allelic have no frequency, so freq_ex_n_families <= 1 drops them
    assert sorted(set(df.select(KEY).rows())) == EXPECTED_HIGH
    info = json.loads(Path(f"{out}.freq.json").read_text())
    assert (info["cohort"], info["label"], info["version"], info["family"]) == ("C", "L", 2, "FAMA")
    assert info["output"] == "out.tsv" or info["output"].endswith("out.tsv")


def test_filter_freq_expression_without_freq_is_an_error(tmp_path, fama_parquet):
    cfg = write_config(tmp_path, CONFIG)
    result = CliRunner().invoke(cli, ["filter", str(fama_parquet), "-F", str(cfg), "-o", str(tmp_path / "o")])
    assert result.exit_code != 0
    assert "--freq" in result.output


def test_filter_freq_without_expression(tmp_path, fama_parquet):
    out = tmp_path / "out"
    result = CliRunner().invoke(cli, ["filter", str(fama_parquet), "--freq", str(C / "v1"), "-o", str(out)])
    assert result.exit_code == 0, result.output
    df = pl.read_csv(f"{out}.tsv", separator="\t", infer_schema_length=0)
    assert df.height == table("FAMA").height * 3  # three members, melted
    assert json.loads(Path(f"{out}.freq.json").read_text())["version"] == 1


def test_filter_tsv_input_with_freq(tmp_path):
    cfg = write_config(tmp_path, CONFIG)
    out = tmp_path / "out"
    result = CliRunner().invoke(cli, ["filter", str(TABLES / "FAMA.rare.annotated.tsv"), "-F", str(cfg),
                                      "--freq", str(C), "-o", str(out)])
    assert result.exit_code == 0, result.output
    df = pl.read_csv(f"{out}.tsv", separator="\t")
    assert sorted(set(df.select(KEY).rows())) == EXPECTED_HIGH


def test_filter_dnm_with_freq(tmp_path, fama_parquet):
    ped = tmp_path / "ped.tsv"
    ped.write_text("FID\tsample_id\tFatherBarcode\tMotherBarcode\tSex\tPheno\n"
                   "FAMA\tF1\t0\t0\t1\t1\nFAMA\tM1\t0\t0\t2\t1\nFAMA\tC1\tF1\tM1\t1\t2\n")
    cfg = write_config(tmp_path, """
quality:
  sample_dp_min: 10
  sample_gq_min: 18
expression: freq_ex_n_families = 0
dnm:
  enabled: true
  parent_dp_min: 10
  parent_gq_min: 18
  parent_vaf_max: 0.02
""")
    out = tmp_path / "dnm"
    result = CliRunner().invoke(cli, ["filter", str(fama_parquet), "-p", str(ped), "-F", str(cfg),
                                      "--freq", str(C), "-o", str(out)])
    assert result.exit_code == 0, result.output
    df = pl.read_csv(f"{out}.tsv", separator="\t")
    # chr1:155: C1 0/1, both parents 0/0, in no other family
    assert df.select(KEY).unique().rows() == [("chr1", 155, "C", "T")]
    assert df["freq_ex_n_families"].to_list() == [0]
    assert Path(f"{out}.freq.json").is_file()


def test_freq_command_matches_freq_tables_wombat(tmp_path):
    out = tmp_path / "C.results.L.tsv"
    result = CliRunner().invoke(cli, ["freq", str(TABLES / "C.results.tsv"), "--freq", str(C), "-o", str(out)])
    assert result.exit_code == 0, result.output
    ours = out.read_text().splitlines()
    theirs = (TABLES / "C.results.L.freq_tables.tsv").read_text().splitlines()
    assert ours[0] == theirs[0]
    assert len(ours) == len(theirs)
    head = ours[0].split("\t")
    for a, b in zip(ours[1:], theirs[1:]):
        ra, rb = dict(zip(head, a.split("\t"))), dict(zip(head, b.split("\t")))
        # The table's own columns as they were read
        assert [ra[c] for c in head[:6]] == [rb[c] for c in head[:6]]
        if rb["freq_ac"]:
            assert a == b  # a site: the same line
        elif ra["#CHROM"] in ("chrY",) or "," in ra["ALT"]:
            assert all(ra[c] == "" for c in head[6:])  # not counted: empty in both
        else:
            # counted, no ALT in the cohort: AN from the arrays where freq_tables leaves nothing
            assert ra["freq_ac"] == "0" and ra["freq_an"] != ""
    rows = {tuple(r.split("\t")[:4]): dict(zip(head, r.split("\t"))) for r in ours[1:]}
    assert (rows["chr1", "300", "T", "C"]["freq_an"], rows["chr1", "700", "C", "A"]["freq_an"]) == ("8", "10")
    info = json.loads(out.with_suffix(".json").read_text())
    ref = json.loads((TABLES / "C.results.L.freq_tables.json").read_text())
    for k in ("label", "version", "cohort", "format", "rows", "rows_with_frequencies"):
        assert info[k] == ref[k], k
    assert "freq_ex_ac" not in head


def test_freq_command_default_output_name(tmp_path):
    t = tmp_path / "C.results.tsv"
    shutil.copy(TABLES / "C.results.tsv", t)
    result = CliRunner().invoke(cli, ["freq", str(t), "--freq", str(C), "--stratum", "anc_eur"])
    assert result.exit_code == 0, result.output
    assert (tmp_path / "C.results.L.tsv").is_file() and (tmp_path / "C.results.L.json").is_file()
    head = (tmp_path / "C.results.L.tsv").read_text().split("\n")[0].split("\t")
    assert "freq_anc_eur_f_af" in head
