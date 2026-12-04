#!/usr/bin/env python3
"""Build the cohort-frequency fixture of tests/test_freq.py with ghfc-ngs's freq_tables.

Everything here is synthetic: families FAMA, FAMB and FAMC, members F1 M1 C1 S1 U1 X1 X2, short
contigs. Run it again only when the accumulator format changes:

    uv run --with numpy --with zstandard python tests/freq/build_fixture.py \\
        --freq-tables ~/Workspace/ghfc-ngs/modules/freq/scripts/freq_tables

It needs bcftools, bgzip and tabix on the PATH. It writes, under tests/freq/:

- data/: a ghfc-ngs data directory holding
  - cohorts/C/freq/L/v1 (FAMA alone, from scratch), v2 (FAMA and FAMB, an update of v1), and
    current, naming v2;
  - cohorts/C_noA/freq/L/v1 (FAMB alone), with no current file: the cohort without FAMA;
  - families/<S1>/<S2>/<FID>/freq/: the shares of FAMA and FAMB;
- tables/<FID>.rare.annotated.tsv: each family's records as `bcftools query` writes them for
  `wombat prepare` (FAMC is in no accumulator);
- tables/C.results.tsv: a cohort Wombat table, and tables/C.results.L.sites_join.tsv (and .json),
  the table left-joined with v2's sites.parquet: the reference `wombat freq` must match on every
  row with a site. Written here by a plain Polars join, the one `freq_tables wombat` did until
  ghfc-ngs FREQ_WOMBAT moved to `wombat freq` (bourgeron-lab/ghfc-ngs#91) and the subcommand went;
- lookup.tsv: AN read by `freq_tables lookup` in v2, to check pywombat's reader against;
- build.json: the ghfc-ngs commit of freq_tables.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent

LENGTHS = {f"chr{i}": 5000 for i in range(1, 23)}
LENGTHS["chrX"] = 3_000_000  # PAR1 (10,001-2,781,479) and some non-PAR chrX: three AN frames
LENGTHS["chrY"] = 5000       # in the tables only: the accumulators do not count chrY

# Masks (0-based, half-open): callable everywhere below, except the gaps
BASE = [("chr1", 0, 4000), ("chr2", 0, 5000), ("chrX", 0, 3_000_000)]
MASKS = {
    "F1": BASE,
    "M1": [("chr1", 0, 150), ("chr1", 160, 4000), ("chr2", 0, 5000), ("chrX", 0, 3_000_000)],
    "C1": BASE,
    "S1": [("chr1", 0, 1000), ("chr2", 0, 5000), ("chrX", 0, 3_000_000)],
    "U1": BASE,
}
# Raw labels (ancestry region, platform); "unknown" is no label
LABELS = {"F1": ("EUR", "novaseq_x"), "M1": ("MAGHREB", "hiseq_x"), "C1": ("EUR", "unknown"),
          "S1": ("AFR", "novaseq_6000"), "U1": ("CSA", "mgi_dnbseq")}
# Counted members: sample, chrX ploidy outside the PARs, inside them, founder
MEMBERS = {
    "FAMA": [("F1", 1, 2, 1), ("M1", 2, 2, 1), ("C1", 1, 2, 0)],
    "FAMB": [("S1", 1, 2, 1), ("U1", 0, 0, 1)],
}
# Records: chrom, pos, ref, alt, genotypes as GT:GQ:DP (the order of the VCF)
RECORDS = {
    "FAMA": (["F1", "M1", "C1"], [
        ("chr1", 100, "A", "G", ["0/1:40:30", "0/0:40:30", "0/1:40:30"]),     # transmitted, FAMB has it too
        ("chr1", 155, "C", "T", ["0/0:40:30", "0/0:40:30", "0/1:40:30"]),     # M1 called outside her mask
        ("chr1", 200, "G", "A", ["0/1:40:30", "0/0:40:30", "./.:0:0"]),       # C1 no-call inside his mask
        ("chr1", 300, "T", "C", ["0/1:10:30", "0/0:40:30", "0/0:40:30"]),     # F1 GQ 10: in no site
        ("chr1", 3500, "C", "G", ["0/1:40:30", "0/0:40:30", "0/1:40:30"]),    # S1 out of her mask
        ("chr2", 50, "A", "AT", ["1/1:40:30", "0/1:40:30", "1/1:40:30"]),     # an indel, homozygotes
        ("chrX", 50000, "A", "G", ["0/1:40:30", "0/0:40:30", "0/1:40:30"]),   # PAR1: diploid for XY
        ("chrX", 2900000, "C", "T", ["1/1:40:30", "0/1:40:30", "1/1:40:30"]),  # non-PAR: hemizygous XY
        ("chrX", 2950000, "G", "C", ["0/0:40:30", "0/1:40:30", "0/0:40:30"]),  # chrX, third frame
        ("chrY", 2000, "A", "T", ["1/1:40:30", "0/0:40:30", "1/1:40:30"]),     # not counted
        ("chr2", 900, "T", "A,C", ["0/1:40:30", "0/2:40:30", "0/0:40:30"]),    # multi-allelic: not counted
    ]),
    "FAMB": (["S1", "U1"], [
        ("chr1", 100, "A", "G", ["0/1:40:30", "0/0:40:30"]),
        ("chr1", 500, "G", "T", ["1/1:40:30", "0/1:40:30"]),
        ("chr2", 3000, "C", "A", ["0/0:40:30", "0/1:40:30"]),                  # only U1 (anc_other) carries
        ("chrX", 2900000, "C", "T", ["0/0:40:30", "1/1:40:30"]),               # U1 of unknown sex: not counted
    ]),
    # In no accumulator: a family filtered before the next freq run
    "FAMC": (["X1", "X2"], [
        ("chr1", 100, "A", "G", ["0/1:40:30", "0/0:40:30"]),
        ("chr1", 700, "C", "A", ["0/1:40:30", "0/1:40:30"]),                   # private
        ("chr1", 4500, "T", "G", ["0/1:40:30", "0/0:40:30"]),                  # private, out of every mask
        ("chrX", 2900000, "C", "T", ["0/1:40:30", "0/0:40:30"]),
    ]),
}
LOOKUP = [("chr1", [100, 155, 300, 500, 700, 1500, 3500, 4500]), ("chr2", [50, 3000]),
          ("chrX", [50000, 2900000, 2950000])]
LOOKUP_STRATA = [None, "anc_eur", "anc_afr", "anc_maghreb", "anc_amr", "anc_other",
                 "plat_novaseq_x", "plat_hiseq_x", "plat_novaseq_6000", "plat_other"]


def shards(fid):
    stripped = fid.replace("-", "").replace(".", "").replace("_", "")
    return stripped[-1].upper(), stripped[-2].upper()


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=isinstance(cmd, str), check=True, capture_output=True, text=True, **kw)


def write_mask(name):
    with open(f"{name}.bed", "w") as fh:
        for c, s, e in MASKS[name]:
            fh.write(f"{c}\t{s}\t{e}\n")
    path = f"{name}.callable_gq20dp10.bed.gz"
    sh(f"bgzip -c {name}.bed > {path} && tabix -p bed {path}")
    return path


def sorted_records(fid):
    samples, records = RECORDS[fid]
    order = {c: i for i, c in enumerate(LENGTHS)}
    return samples, sorted(records, key=lambda r: (order[r[0]], r[1]))


def write_vcf(fid):
    samples, records = sorted_records(fid)
    header = ["##fileformat=VCFv4.2",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">']
    header += [f"##contig=<ID={c},length={n}>" for c, n in LENGTHS.items()]
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples))
    with open(f"{fid}.vcf", "w") as fh:
        fh.write("\n".join(header) + "\n")
        for c, p, ref, alt, gts in records:
            fh.write(f"{c}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:GQ:DP\t" + "\t".join(gts) + "\n")
    sh(f"bgzip -c {fid}.vcf > {fid}.rare.vcf.gz && tabix -p vcf {fid}.rare.vcf.gz")
    return f"{fid}.rare.vcf.gz"


def write_table(fid, path):
    """The family's records as BCF2PARQUET's `bcftools query` writes them: GT:DP:GQ:AD per sample."""
    samples, records = sorted_records(fid)
    cols = ["#CHROM", "POS", "REF", "ALT", "QUAL", "FILTER", "(null)"]
    cols += [f"{s}:GT:{s}:DP:{s}:GQ:{s}:AD" for s in samples]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for i, (c, p, ref, alt, gts) in enumerate(records):
            info = f"VEP_SYMBOL=GENE{i + 1};VEP_IMPACT={'HIGH' if i % 2 == 0 else 'MODERATE'}"
            fields = []
            for g in gts:
                gt, gq, dp = g.split(":")
                dp_i = int(dp)
                n_alt = sum(1 for a in gt.replace("|", "/").split("/") if a not in ("0", "."))
                alt_depth = dp_i // 2 if n_alt == 1 else (dp_i if n_alt >= 2 else 0)
                fields.append(f"{gt}:{dp}:{gq}:{dp_i - alt_depth},{alt_depth}")
            fh.write("\t".join([c, str(p), ref, alt, "50", "PASS", info] + fields) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--freq-tables", required=True, type=Path, help="ghfc-ngs modules/freq/scripts/freq_tables")
    ap.add_argument("--out", type=Path, default=HERE, help="where data/, tables/ and lookup.tsv go")
    args = ap.parse_args()
    script = args.freq_tables.resolve()
    args.out = args.out.resolve()
    python = sys.executable

    def run(*a):
        return sh([python, str(script), *a])

    data = args.out / "data"
    tables = args.out / "tables"
    for d in (data, tables):
        if d.exists():
            shutil.rmtree(d)
    tables.mkdir(parents=True)

    with tempfile.TemporaryDirectory() as work:
        os.chdir(work)
        with open("ref.fai", "w") as fh:
            for c, n in LENGTHS.items():
                if c != "chrY":
                    fh.write(f"{c}\t{n}\t0\t60\t61\n")
        masks = {s: write_mask(s) for s in MASKS}
        os.makedirs("shares")
        share_tsv = {}
        for fid, rows in MEMBERS.items():
            vcf = write_vcf(fid)
            with open(f"{fid}.members.tsv", "w") as fh:
                fh.write("sample\tmask\tpx\tppar\tfounder\tancestry\tplatform\n")
                for s, px, ppar, founder in rows:
                    fh.write(f"{s}\t{masks[s]}\t{px}\t{ppar}\t{founder}\t{LABELS[s][0]}\t{LABELS[s][1]}\n")
            run("family", "--vcf", vcf, "--members", f"{fid}.members.tsv", "--out-prefix", f"shares/{fid}.L")
            share_tsv[fid] = f"shares/{fid}.L.share.tsv"

        def cohort(out, fids, version, previous=None):
            a = ["cohort", "--label", "L", "--cohort", out.parts[-4], "--version", str(version),
                 "--shares", *[share_tsv[f] for f in fids], "--share-dirs", "shares", "--mask-dirs", ".",
                 "--fai", "ref.fai", "--out", str(out)]
            if previous:
                a += ["--previous", str(previous)]
            run(*a)

        c = data / "cohorts" / "C" / "freq" / "L"
        cohort(c / "v1", ["FAMA"], 1)
        cohort(c / "v2", ["FAMA", "FAMB"], 2, previous=c / "v1")
        (c / "current").write_text("v2\n")
        cohort(data / "cohorts" / "C_noA" / "freq" / "L" / "v1", ["FAMB"], 1)

        for fid in MEMBERS:
            dest = data.joinpath("families", *shards(fid), fid, "freq")
            dest.mkdir(parents=True)
            for name in os.listdir("shares"):
                if name.startswith(f"{fid}.L."):
                    shutil.copy(os.path.join("shares", name), dest / name)

        with open(args.out / "lookup.tsv", "w") as fh:
            fh.write("version\tstratum\tchrom\tpos\tan\tf_an\n")
            for stratum in LOOKUP_STRATA:
                for chrom, positions in LOOKUP:
                    a = ["lookup", "--version-dir", str(c / "v2"), "--chrom", chrom]
                    if stratum:
                        a += ["--stratum", stratum]
                    for line in run(*a, *map(str, positions)).stdout.strip().split("\n"):
                        p, an, f_an = line.split("\t")
                        fh.write(f"v2\t{stratum or '.'}\t{chrom}\t{p}\t{an}\t{f_an}\n")

    for fid in RECORDS:
        write_table(fid, tables / f"{fid}.rare.annotated.tsv")

    # A cohort Wombat table: a site, a counted variant with no site, a private variant of a
    # family in no accumulator, chrY, a multi-allelic ALT; text kept as written ("007", "")
    with open(tables / "C.results.tsv", "w") as fh:
        fh.write("#CHROM\tPOS\tREF\tALT\tsample\tscore\n")
        fh.write("chr1\t500\tG\tT\tS1\t007\n")
        fh.write("chr1\t100\tA\tG\tC1\t1.50\n")
        fh.write("chr1\t300\tT\tC\tF1\t\n")
        fh.write("chr1\t700\tC\tA\tX1\t2\n")
        fh.write("chrX\t2900000\tC\tT\tC1\t3\n")
        fh.write("chrY\t2000\tA\tT\tF1\t4\n")
        fh.write("chr2\t900\tT\tA,C\tF1\t5\n")
    write_sites_join(tables / "C.results.tsv", c / "v2", tables / "C.results.L.sites_join")

    commit = subprocess.run(["git", "-C", str(script.parent), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    with open(args.out / "build.json", "w") as fh:
        json.dump({"freq_tables": "ghfc-ngs modules/freq/scripts/freq_tables", "ghfc_ngs_commit": commit,
                   "format": json.load(open(c / "v2" / "freq.json"))["format"]}, fh, indent=1)
        fh.write("\n")
    print(f"fixture written to {args.out}")


# The sites columns of a cohort Wombat table, as freq_<column>: ghfc-ngs's former WOMBAT_COLUMNS
SITES_JOIN_COLUMNS = ["ac", "an", "af", "n_families", "f_ac", "f_an", "f_af", "f_n_families",
                      "grpmax", "grpmax_af", "f_grpmax", "f_grpmax_af"]


def write_sites_join(table, version_dir, out):
    """The table left-joined on #CHROM POS REF ALT with the version's sites.parquet, its own
    columns as read and SITES_JOIN_COLUMNS as freq_<column> at the end, empty where a row has no
    site: what `freq_tables wombat` wrote (TSV, float_precision 6) and its JSON."""
    import polars as pl

    info = json.load(open(version_dir / "freq.json"))
    df = pl.read_csv(table, separator="\t", infer_schema=False, quote_char=None)
    keys = ["chrom", "pos", "ref", "alt"]
    sites = pl.read_parquet(version_dir / "sites.parquet", columns=keys + SITES_JOIN_COLUMNS).rename(
        {**{k: f"_{k}" for k in keys}, **{c: f"freq_{c}" for c in SITES_JOIN_COLUMNS}})
    joined = df.with_row_index("_row") \
        .with_columns(pl.col("POS").cast(pl.Int64, strict=False).alias("_pos")) \
        .join(sites, left_on=["#CHROM", "_pos", "REF", "ALT"], right_on=["_chrom", "_pos", "_ref", "_alt"],
              how="left") \
        .sort("_row")
    joined.select(df.columns + [f"freq_{c}" for c in SITES_JOIN_COLUMNS]).write_csv(
        f"{out}.tsv", separator="\t", quote_style="never", null_value="", float_precision=6)
    with open(f"{out}.json", "w") as fh:
        json.dump({"label": info.get("label"), "version": info.get("version"), "cohort": info.get("cohort"),
                   "format": info.get("format"), "table": Path(table).name, "rows": df.height,
                   "rows_with_frequencies": joined.filter(pl.col("freq_ac").is_not_null()).height}, fh, indent=1)


if __name__ == "__main__":
    main()
