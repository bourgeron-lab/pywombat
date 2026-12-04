"""Cohort allele frequencies from the ghfc-ngs ``freq`` step (accumulator format 2).

The ``freq`` step of ghfc-ngs keeps, per cohort and ``freq_label``, versions of two accumulators
under ``DATA/cohorts/<cohort>/freq/<label>/v<N>/``:

- ``sites.parquet``: per variant with an ALT allele in a counted member, AC, AN, AF, carriers and
  carrier families, for all members (``ac an af ...``), founders (``f_*``), the ancestry group
  maximum (``grpmax grpmax_af f_grpmax f_grpmax_af``) and each stratum (``<s>_*``, ``<s>_f_*``);
- ``an/<chrom>.<set>.u16.zst`` with ``an/index.json``: alleles called with confidence per base
  (uint16, zstd frames of ``frame`` bases), so a variant nobody else carries still has a true
  denominator;
- ``counts.parquet`` (the summed family shares, with ``an_fix``), ``manifest.tsv`` (the counted
  members of every family, and the share file each family contributed) and ``freq.json``.

This module reads one version and adds ``freq_<column>`` columns to a Wombat table, keyed on
``#CHROM POS REF ALT``, with the names of the cohort Wombat tables that ghfc-ngs writes
(``FREQ_WOMBAT``). Variants missing from ``sites.parquet`` get their AN from the arrays; the
counts outside the table's own family (``freq_ex_*``) subtract the family's share.
"""

from __future__ import annotations

import json
import re
import sys
from array import array
from pathlib import Path
from typing import Iterable, Optional, Sequence

import polars as pl
import zstandard

FORMAT = 2
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
# The pseudo-autosomal regions of chrX, 0-based half-open, as freq_tables counts them
PARS = [(10000, 2781479), (155701382, 156030895)]
KEYS = ["chrom", "pos", "ref", "alt"]
TABLE_KEYS = ["#CHROM", "POS", "REF", "ALT"]
PREFIX = "freq_"

# The columns of the cohort Wombat tables (freq_tables WOMBAT_COLUMNS), as freq_<column>
DEFAULT_COLUMNS = [
    "ac", "an", "af", "n_families",
    "f_ac", "f_an", "f_af", "f_n_families",
    "grpmax", "grpmax_af", "f_grpmax", "f_grpmax_af",
]
# Outside the table's own family, as freq_<column>
OUTSIDE_COLUMNS = [f"ex_{p}{c}" for p in ("", "f_") for c in ("ac", "an", "af", "n_families")]
GRPMAX_COLUMNS = {"grpmax": "", "grpmax_af": "", "f_grpmax": "f_", "f_grpmax_af": "f_"}
STATS = ("ac", "an", "af", "n_het", "n_hom", "n_hemi", "n_families")
FREQ_OPTIONS = {"columns", "strata", "outside_family"}

_FREQ_TERM = re.compile(r"(?<![\w.])freq_[\w.]*")


class FreqError(ValueError):
    """An accumulator that cannot be read, or a request it cannot answer."""


# ---------------------------------------------------------------------------------------------
# Finding a version
# ---------------------------------------------------------------------------------------------

def _version_number(path: Path) -> Optional[int]:
    m = re.fullmatch(r"v(\d+)", path.name)
    return int(m.group(1)) if m else None


def resolve_version(path: Path | str) -> Path:
    """The version directory that ``path`` names.

    ``path`` is either a version (``.../freq/<label>/v<N>``, which must hold ``freq.json``) or a
    label directory (``.../freq/<label>``): then the version its ``current`` file names, or,
    without one (a tree of the first increment), the highest ``v<N>`` with a ``freq.json``.
    """
    path = Path(path)
    if not path.is_dir():
        raise FreqError(f"{path}: no such directory")
    if _version_number(path) is not None:
        if not (path / "freq.json").is_file():
            raise FreqError(f"{path}: no freq.json, an incomplete version")
        return path
    current = path / "current"
    if current.is_file():
        name = current.read_text().strip()
        version = path / name
        if _version_number(version) is None or not (version / "freq.json").is_file():
            raise FreqError(f"{current} names {name!r}, which is not a complete version")
        return version
    versions = sorted(
        (v for v in path.iterdir() if v.is_dir() and _version_number(v) is not None
         and (v / "freq.json").is_file()),
        key=_version_number,
    )
    if not versions:
        raise FreqError(
            f"{path}: neither a version (v<N> with freq.json) nor a label directory holding one"
        )
    return versions[-1]


def family_dir(data_dir: Path, fid: str) -> Path:
    """A family's directory in a ghfc-ngs data tree (lib/Sharding.groovy)."""
    stripped = re.sub(r"[-._]", "", fid)
    if len(stripped) < 2:
        raise FreqError(f"family {fid!r}: too short to shard")
    return data_dir / "families" / stripped[-1].upper() / stripped[-2].upper() / fid


# ---------------------------------------------------------------------------------------------
# One version
# ---------------------------------------------------------------------------------------------

class FreqVersion:
    """One version of a cohort's accumulators."""

    def __init__(self, path: Path | str):
        self.requested = Path(path)
        self.dir = resolve_version(path)
        with open(self.dir / "freq.json") as fh:
            self.info = json.load(fh)
        fmt = self.info.get("format")
        if fmt != FORMAT:
            raise FreqError(
                f"{self.dir}: accumulator format {fmt}, this pywombat reads format {FORMAT}"
            )
        self.sites_path = self.dir / "sites.parquet"
        self.counts_path = self.dir / "counts.parquet"
        if not self.sites_path.is_file():
            raise FreqError(f"{self.dir}: no sites.parquet")
        self.sites_schema = pl.read_parquet_schema(self.sites_path)
        self.strata = list(self.info.get("strata", {}))
        self.grpmax_strata = list(self.info.get("grpmax_strata", []))
        self.frame = int(self.info.get("frame", 1_000_000))
        self.min_gq = int(self.info.get("min_gq", 20))
        self.min_dp = int(self.info.get("min_dp", 10))
        self._index = None
        self._manifest = None

    # -- identity -------------------------------------------------------------------------------
    @property
    def cohort(self) -> Optional[str]:
        return self.info.get("cohort")

    @property
    def label(self) -> Optional[str]:
        return self.info.get("label")

    @property
    def version(self) -> Optional[int]:
        return self.info.get("version")

    @property
    def data_dir(self) -> Optional[Path]:
        """DATA, when the version sits at DATA/cohorts/<cohort>/freq/<label>/v<N>."""
        p = self.dir.resolve()
        if len(p.parents) > 4 and p.parents[1].name == "freq" and p.parents[3].name == "cohorts":
            return p.parents[4]
        return None

    def describe(self) -> dict:
        return {"cohort": self.cohort, "label": self.label, "version": self.version,
                "format": self.info.get("format"), "version_dir": str(self.dir)}

    # -- columns --------------------------------------------------------------------------------
    def split_column(self, column: str) -> tuple[str, str]:
        """A sites column as (count-set prefix, statistic): ``anc_eur_f_af`` -> (``anc_eur_f_``,
        ``af``). The group maximum columns are (prefix, ``grpmax``) or (prefix, ``grpmax_af``)."""
        if column in GRPMAX_COLUMNS:
            return GRPMAX_COLUMNS[column], column[len(GRPMAX_COLUMNS[column]):]
        base, rest = "", column
        for s in sorted(self.strata, key=len, reverse=True):
            if column.startswith(s + "_"):
                base, rest = s + "_", column[len(s) + 1:]
                break
        if rest.startswith("f_") and rest[2:] in STATS:
            return base + "f_", rest[2:]
        return base, rest

    def an_set(self, prefix: str) -> str:
        """The AN array of a count-set prefix: '' all, 'f_' founders, '<s>_' <s>.all, '<s>_f_'
        <s>.founders."""
        stratum, value = prefix, "all"
        if prefix == "f_" or (prefix.endswith("_f_") and prefix[:-3] in self.strata):
            stratum, value = prefix[:-2], "founders"
        stratum = stratum[:-1] if stratum.endswith("_") else stratum
        return f"{stratum}.{value}" if stratum else value

    # -- AN arrays ------------------------------------------------------------------------------
    @property
    def index(self) -> dict:
        if self._index is None:
            with open(self.dir / "an" / "index.json") as fh:
                self._index = json.load(fh)
        return self._index

    def an_at(self, chrom: str, positions: Sequence[int], set_name: str = "all") -> list[Optional[int]]:
        """The AN array of one set (``all``, ``founders``, ``<stratum>.all``, ...) at 1-based
        positions of one chromosome, decompressing only the frames they fall in. A chromosome
        outside the accumulators gives None; a set nobody is in (an empty frame list) gives 0."""
        entry = self.index.get(chrom)
        if entry is None:
            return [None] * len(positions)
        if set_name not in entry:
            raise FreqError(f"{self.dir}: no AN array {set_name!r} on {chrom}")
        frames = entry[set_name]
        out = [0] * len(positions)
        if not frames:
            return out
        by_frame: dict[int, list[int]] = {}
        for i, p in enumerate(positions):
            by_frame.setdefault((int(p) - 1) // self.frame, []).append(i)
        dctx = zstandard.ZstdDecompressor()
        with open(self.dir / "an" / f"{chrom}.{set_name}.u16.zst", "rb") as fh:
            for f, idx in sorted(by_frame.items()):
                if f < 0 or f >= len(frames):
                    continue
                offset, size = frames[f]
                fh.seek(offset)
                values = array("H")
                values.frombytes(dctx.decompress(fh.read(size)))
                if sys.byteorder == "big":
                    values.byteswap()
                for i in idx:
                    p0 = int(positions[i]) - 1 - f * self.frame
                    out[i] = values[p0] if 0 <= p0 < len(values) else 0
        return out

    # -- manifest and shares --------------------------------------------------------------------
    @property
    def manifest(self) -> pl.DataFrame:
        if self._manifest is None:
            path = self.dir / "manifest.tsv"
            if not path.is_file():
                raise FreqError(f"{self.dir}: no manifest.tsv")
            self._manifest = pl.read_csv(path, separator="\t", infer_schema=False, quote_char=None)
        return self._manifest

    def family_members(self, fid: str) -> pl.DataFrame:
        return self.manifest.filter(pl.col("family") == fid)

    def share_path(self, fid: str) -> Path:
        """The share this version counted for a family, as its manifest names it."""
        rows = self.family_members(fid)
        if rows.height == 0:
            raise FreqError(f"family {fid} is not in {self.dir}")
        data = self.data_dir
        if data is None:
            raise FreqError(
                f"{self.dir} is not inside a ghfc-ngs data tree (DATA/cohorts/<cohort>/freq/"
                f"<label>/v<N>): cannot find the share of {fid}"
            )
        path = family_dir(data, fid) / "freq" / rows["share"][0]
        if not path.is_file():
            raise FreqError(f"the share of {fid} that {self.dir} counted is missing: {path}")
        return path

    # -- lookups --------------------------------------------------------------------------------
    def _rows_at(self, path: Path, keys: pl.DataFrame, columns: list[str]) -> pl.DataFrame:
        """The rows of a sorted parquet (chrom, pos, ref, alt, ...) with these exact keys, one
        chromosome at a time, so a reader reads only the row groups it needs."""
        parts = []
        for chrom in keys["chrom"].unique().to_list():
            sub = keys.filter(pl.col("chrom") == chrom)
            pos = sub["pos"].unique()
            part = (
                pl.scan_parquet(path)
                .filter((pl.col("chrom") == chrom)
                        & pl.col("pos").is_between(pos.min(), pos.max())
                        & pl.col("pos").is_in(pos.to_list()))
                .select(KEYS + columns)
                .collect()
            )
            parts.append(part.join(sub.select(KEYS), on=KEYS, how="semi"))
        if not parts:
            return pl.DataFrame(schema={**{k: keys.schema[k] for k in KEYS},
                                        **{c: self.sites_schema.get(c, pl.Int64) for c in columns}})
        return pl.concat(parts, how="vertical_relaxed")

    def lookup(self, keys: pl.DataFrame, columns: list[str]) -> tuple[pl.DataFrame, dict]:
        """``columns`` of sites.parquet for unique keys (chrom str, pos int64, ref, alt), plus
        ``_freq_source``: 'site' (a row of sites.parquet), 'an' (counted, no ALT: AN from the
        arrays, the counts 0) or null (not counted: another contig, a multi-allelic ALT)."""
        keys = keys.select(KEYS).unique()
        in_scope = keys.filter(
            pl.col("chrom").is_in(CHROMS)
            & ~pl.col("alt").str.contains(",", literal=True)
            & ~pl.col("alt").is_in(["*", "."])
            & pl.col("pos").is_not_null()
        )
        found = self._rows_at(self.sites_path, in_scope, columns)
        found = found.with_columns(
            [pl.col(c).cast(self.sites_schema[c]) for c in columns]
        ).with_columns(pl.lit("site").alias("_freq_source"))
        missing = in_scope.join(found.select(KEYS), on=KEYS, how="anti")
        filled = self._fill(missing, columns)
        out = pl.concat([found, filled], how="vertical_relaxed") if filled.height else found
        counts = {"keys": keys.height, "keys_with_site": found.height, "keys_from_an": filled.height,
                  "keys_not_counted": keys.height - in_scope.height}
        return out, counts

    def _fill(self, missing: pl.DataFrame, columns: list[str]) -> pl.DataFrame:
        """The columns at counted variants with no site: AN from the arrays less the summed
        an_fix of counts.parquet at the same key; AC and the counts 0; AF 0 where AN > 0; no
        group maximum, its AF 0 where a named ancestry group has AN > 0 (as freq_tables)."""
        schema = {c: self.sites_schema[c] for c in columns}
        if missing.height == 0:
            return pl.DataFrame(schema={**{k: missing.schema[k] for k in KEYS}, **schema,
                                        "_freq_source": pl.Utf8})
        prefixes: set[str] = set()
        for c in columns:
            prefix, stat = self.split_column(c)
            if stat in ("an", "af"):
                prefixes.add(prefix)
            elif stat == "grpmax_af":
                prefixes.update(f"{s}_{prefix}" for s in self.grpmax_strata)
        prefixes_l = sorted(prefixes)
        fix_cols = [p + "an_fix" for p in prefixes_l]
        df = missing.sort(KEYS)
        # The arrays, one chromosome at a time
        an_raw = {p: [] for p in prefixes_l}
        for chrom, sub in df.group_by("chrom", maintain_order=True):
            pos = sub["pos"].to_list()
            for p in prefixes_l:
                an_raw[p].extend(self.an_at(chrom[0], pos, self.an_set(p)))
        df = df.with_columns([pl.Series(f"_an_{p}", an_raw[p], dtype=pl.Int64) for p in prefixes_l])
        if fix_cols and self.counts_path.is_file():
            counts_schema = pl.read_parquet_schema(self.counts_path)
            have = [c for c in fix_cols if c in counts_schema]
            if have:
                fixes = self._rows_at(self.counts_path, df.select(KEYS), have)
                df = df.join(fixes, on=KEYS, how="left")
        for p in prefixes_l:
            fix = pl.col(p + "an_fix").cast(pl.Int64).fill_null(0) if (p + "an_fix") in df.columns else pl.lit(0)
            df = df.with_columns((pl.col(f"_an_{p}") - fix).alias(f"_an_{p}"))
        exprs = []
        for c in columns:
            prefix, stat = self.split_column(c)
            if stat == "an":
                e = pl.col(f"_an_{prefix}")
            elif stat == "af":
                e = pl.when(pl.col(f"_an_{prefix}") > 0).then(pl.lit(0.0)).otherwise(pl.lit(None))
            elif stat == "grpmax":
                e = pl.lit(None, dtype=pl.Utf8)
            elif stat == "grpmax_af":
                named = [pl.col(f"_an_{s}_{prefix}") > 0 for s in self.grpmax_strata]
                any_an = pl.any_horizontal(named) if named else pl.lit(False)
                e = pl.when(any_an).then(pl.lit(0.0)).otherwise(pl.lit(None))
            else:
                e = pl.lit(0)
            exprs.append(e.cast(schema[c]).alias(c))
        return df.select(KEYS + exprs + [pl.lit("an").alias("_freq_source")])


# ---------------------------------------------------------------------------------------------
# Options and expressions
# ---------------------------------------------------------------------------------------------

def freq_options(config: Optional[dict]) -> dict:
    """The ``freq:`` block of a filter config: ``columns`` (more sites columns), ``strata``
    (every column of these strata), ``outside_family`` (the freq_ex_* columns, default true)."""
    block = (config or {}).get("freq") or {}
    if not isinstance(block, dict):
        raise FreqError("the 'freq' block of the config must be a mapping")
    unknown = set(block) - FREQ_OPTIONS
    if unknown:
        raise FreqError(
            f"unknown key(s) in the 'freq' block: {', '.join(sorted(unknown))} "
            f"(known: {', '.join(sorted(FREQ_OPTIONS))}; the accumulators are given with --freq)"
        )

    def as_list(v):
        if v is None:
            return []
        return [v] if isinstance(v, str) else list(v)

    return {"columns": as_list(block.get("columns")), "strata": as_list(block.get("strata")),
            "outside_family": bool(block.get("outside_family", True))}


def expression_uses_freq(expression: Optional[str]) -> bool:
    """Whether a filter expression names a freq_* column."""
    return bool(expression) and bool(_FREQ_TERM.search(expression))


# ---------------------------------------------------------------------------------------------
# Annotating a table
# ---------------------------------------------------------------------------------------------

def _sample_columns(df: pl.DataFrame) -> dict[str, str]:
    """sample -> its column (``<ID>:GT:<ID>:DP:<ID>:GQ:<ID>:AD``) in a wide Wombat table."""
    out = {}
    for c in df.columns:
        if ":" in c and c.split(":")[1:2] == ["GT"]:
            out.setdefault(c.split(":", 1)[0], c)
    return out


class FreqAnnotator:
    """Adds freq_* columns to Wombat tables from one version of a cohort's accumulators."""

    def __init__(self, version: FreqVersion, columns: Iterable[str] = (), strata: Iterable[str] = (),
                 outside_family: bool = True, family: Optional[str] = None):
        self.version = version
        wanted = list(DEFAULT_COLUMNS)
        bad_strata = [s for s in strata if s not in version.strata]
        if bad_strata:
            raise FreqError(f"unknown stratum {', '.join(bad_strata)}; known: {', '.join(version.strata)}")
        for s in strata:
            wanted += [c for c in version.sites_schema if c.startswith(s + "_")]
        for c in columns:
            c = c[len(PREFIX):] if c.startswith(PREFIX) else c
            if c not in version.sites_schema or c in KEYS:
                valid = [x for x in version.sites_schema if x not in KEYS]
                raise FreqError(f"no column {c!r} in sites.parquet; known: {', '.join(valid)}")
            wanted.append(c)
        self.columns = list(dict.fromkeys(wanted))
        self.outside_family = outside_family
        self.family = family
        self.stats = {"rows": 0, "keys": 0, "keys_with_site": 0, "keys_from_an": 0,
                      "keys_not_counted": 0}
        self.family_info: dict = {}
        self._own: Optional[tuple] = None

    @property
    def output_columns(self) -> list[str]:
        cols = [PREFIX + c for c in self.columns]
        if self.outside_family:
            cols += [PREFIX + c for c in OUTSIDE_COLUMNS]
        return cols

    # -- the family -----------------------------------------------------------------------------
    def _resolve_family(self, df: pl.DataFrame) -> None:
        """The table's family in this version: --freq-family, else the one family of the
        manifest holding the table's samples (none: the family is not counted)."""
        if self._own is not None:
            return
        manifest = self.version.manifest
        fid = self.family
        how = "given"
        if fid is None:
            samples = list(_sample_columns(df))
            fams = manifest.filter(pl.col("sample").is_in(samples))["family"].unique().sort().to_list()
            if len(fams) > 1:
                raise FreqError(
                    f"the table's samples belong to several families of {self.version.dir}: "
                    f"{', '.join(fams)}; name one with --freq-family"
                )
            fid = fams[0] if fams else None
            how = "from the samples"
        members = self.version.family_members(fid) if fid is not None else manifest.head(0)
        in_version = members.height > 0
        share = None
        if in_version:
            path = self.version.share_path(fid)
            share = pl.read_parquet(path, columns=KEYS + ["ac", "carrier", "f_ac", "f_carrier"])
            self.family_info["share"] = path.name
        self.family_info.update({"family": fid, "family_found": how if fid else None,
                                 "family_in_version": in_version,
                                 "members_counted": members["sample"].to_list(),
                                 "members_missing_from_table": [],
                                 "keys_where_genotypes_disagree_with_share": 0})
        self._own = (fid, members, share)

    def _with_outside(self, df: pl.DataFrame) -> pl.DataFrame:
        """freq_ex_*: the counts less the family's share, AN less the family's called alleles
        (each counted member's ploidy where its genotype is complete with GQ >= min_gq and
        DP >= min_dp, the rule of freq_tables)."""
        self._resolve_family(df)
        fid, members, share = self._own
        P = PREFIX
        if share is None:
            return df.with_columns(
                [pl.col(P + c[3:]).alias(P + c) for c in OUTSIDE_COLUMNS]
            )
        df = df.join(
            share.rename({"chrom": "_k_chrom", "pos": "_k_pos", "ref": "_k_ref", "alt": "_k_alt",
                          "ac": "_own_ac", "carrier": "_own_carrier", "f_ac": "_own_f_ac",
                          "f_carrier": "_own_f_carrier"})
            .with_columns(pl.col("_k_pos").cast(pl.Int64)),
            on=["_k_chrom", "_k_pos", "_k_ref", "_k_alt"], how="left", maintain_order="left",
        )
        cols = _sample_columns(df)
        pos0 = pl.col("_k_pos") - 1
        in_par = pl.lit(False)
        for a, b in PARS:
            in_par = in_par | ((pos0 >= a) & (pos0 < b))
        own_an, own_f_an, own_ac_gt = pl.lit(0, pl.Int64), pl.lit(0, pl.Int64), pl.lit(0, pl.Int64)
        missing_members = []
        for m in members.iter_rows(named=True):
            col = cols.get(m["sample"])
            if col is None:
                missing_members.append(m["sample"])
                continue
            v = pl.col(col).str.split(":")
            gt = v.list.get(0, null_on_oob=True).str.replace_all("|", "/", literal=True)
            dp = v.list.get(1, null_on_oob=True).cast(pl.Int64, strict=False)
            gq = v.list.get(2, null_on_oob=True).cast(pl.Int64, strict=False)
            alleles = gt.str.split("/")
            called = (
                gt.is_not_null() & (gt != "") & ~alleles.list.contains(".")
                & (gq >= self.version.min_gq) & (dp >= self.version.min_dp)
            ).fill_null(False)
            k = alleles.list.eval((pl.element() != "0").cast(pl.Int64)).list.sum().fill_null(0)
            ploidy = (
                pl.when(pl.col("_k_chrom") != "chrX").then(pl.lit(2))
                .when(in_par).then(pl.lit(int(m["ppar"])))
                .otherwise(pl.lit(int(m["px"])))
            ).cast(pl.Int64)
            an = ploidy * called.cast(pl.Int64)
            ac = (
                pl.when(~called | (ploidy == 0)).then(pl.lit(0))
                .when(ploidy == 1).then((k > 0).cast(pl.Int64))
                .otherwise(pl.min_horizontal(k, pl.lit(2)))
            ).cast(pl.Int64)
            own_an = own_an + an
            own_ac_gt = own_ac_gt + ac
            if m["founder"] == "1":
                own_f_an = own_f_an + an
        self.family_info["members_missing_from_table"] = sorted(
            set(self.family_info["members_missing_from_table"]) | set(missing_members))
        df = df.with_columns(
            [own_an.alias("_own_an"), own_f_an.alias("_own_f_an"), own_ac_gt.alias("_own_ac_gt")]
            + [pl.col(c).cast(pl.Int64).fill_null(0)
               for c in ("_own_ac", "_own_carrier", "_own_f_ac", "_own_f_carrier")]
        )
        disagree = df.filter(
            pl.col("_freq_source").is_not_null() & (pl.col("_own_ac") != pl.col("_own_ac_gt"))
        ).select(["_k_chrom", "_k_pos", "_k_ref", "_k_alt"]).unique().height
        self.family_info["keys_where_genotypes_disagree_with_share"] += disagree
        out = []
        for p in ("", "f_"):
            ex_ac = (pl.col(f"{P}{p}ac").cast(pl.Int64) - pl.col(f"_own_{p}ac"))
            ex_an = (pl.col(f"{P}{p}an").cast(pl.Int64) - pl.col(f"_own_{p}an"))
            out += [
                ex_ac.cast(pl.Int32).alias(f"{P}ex_{p}ac"),
                ex_an.cast(pl.Int32).alias(f"{P}ex_{p}an"),
                pl.when(ex_an > 0).then(ex_ac / ex_an).otherwise(pl.lit(None)).cast(pl.Float64)
                .alias(f"{P}ex_{p}af"),
                (pl.col(f"{P}{p}n_families").cast(pl.Int64) - pl.col(f"_own_{p}carrier"))
                .cast(pl.Int32).alias(f"{P}ex_{p}n_families"),
            ]
        df = df.with_columns(out)
        return df.drop([c for c in df.columns if c.startswith("_own_")])

    # -- the table ------------------------------------------------------------------------------
    def annotate(self, df: pl.DataFrame) -> pl.DataFrame:
        """``df`` with the freq_* columns at the end, its rows and their order unchanged. ``df``
        has ``#CHROM POS REF ALT``; the outside-family columns need the wide sample columns of a
        family table (``<ID>:GT:<ID>:DP:<ID>:GQ:<ID>:AD``)."""
        missing = [k for k in TABLE_KEYS if k not in df.columns]
        if missing:
            raise FreqError(f"the table lacks {', '.join(missing)}")
        clash = [c for c in self.output_columns if c in df.columns]
        if clash:
            raise FreqError(f"the table already has {', '.join(clash)}")
        original = df.columns
        df = df.with_columns(
            pl.col("#CHROM").cast(pl.Utf8).alias("_k_chrom"),
            pl.col("POS").cast(pl.Int64, strict=False).alias("_k_pos"),
            pl.col("REF").cast(pl.Utf8).alias("_k_ref"),
            pl.col("ALT").cast(pl.Utf8).alias("_k_alt"),
        )
        keys = df.select(
            pl.col("_k_chrom").alias("chrom"), pl.col("_k_pos").alias("pos"),
            pl.col("_k_ref").alias("ref"), pl.col("_k_alt").alias("alt"),
        )
        found, counts = self.version.lookup(keys, self.columns)
        for k, v in counts.items():
            self.stats[k] += v
        self.stats["rows"] += df.height
        found = found.rename({**{c: PREFIX + c for c in self.columns},
                              "chrom": "_k_chrom", "pos": "_k_pos", "ref": "_k_ref", "alt": "_k_alt"})
        df = df.join(found, on=["_k_chrom", "_k_pos", "_k_ref", "_k_alt"], how="left",
                     maintain_order="left")
        if self.outside_family:
            df = self._with_outside(df)
        return df.select(original + self.output_columns)

    def summary(self) -> dict:
        out = {**self.version.describe(), "columns": self.output_columns, **self.stats}
        if self.outside_family:
            out.update(self.family_info)
        return out


def write_summary(annotator: FreqAnnotator, path: Path | str, **extra) -> None:
    with open(path, "w") as fh:
        json.dump({**annotator.summary(), **extra}, fh, indent=1)
        fh.write("\n")
