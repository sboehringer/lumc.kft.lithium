#!/bin/env python3

"""
Candidate-gene analysis: ion channel/transporter gene families in AD GWAS
==========================================================================

Purpose
-------
1. Retrieves GRCh38 coordinates for a list of candidate genes (via the
   mygene.info REST API -- public, no API key required).
2. Extracts all SNPs within (and around) each of these genes from a GWAS
   Catalog summary-statistics file (e.g. Bellenguez et al. 2022, GCST90027158,
   or the 2026 consensus meta-analysis, GCST90704646/47/48).
3. Reports per gene: number of SNPs tested, top SNP, p-value.
4. Computes TWO Bonferroni thresholds:
   a) NAIVE (conservative): 0.05 / total number of SNPs across all genes -> ignores LD
   b) EFFECTIVE (via LD clumping): 0.05 / number of INDEPENDENT signals -> requires an LD reference file or ldlink access token (see the bottom of this file),
5. Converts the final table to rs numbers. The rs mapping is done on GRCh38
   (hg38) against a local copy of dbSNP (bulk download of the dbSNP VCF,
   ~30 GB, done once and reused across studies; see --dbsnp-dir). GRCh37
   input is lifted over to GRCh38 first. hg19 (GRCh37) coordinates are
   added via a local liftover with the UCSC liftOver chain files
   (downloaded once to --dbsnp-dir).
   Variants without an rs number get an ID in chrN:pos notation (hg19
   coordinates).

All results are written to a subfolder of the output folder named after
the study (<outdir>/<GWAS id>/; the GWAS id is taken from --gwas-id, from
the summary-statistics file name, or from --study-id), per step: always as
pickle, and tables additionally as CSV. Results of online queries
(mygene.info, LDlink) are stored there as well (web_*.json) and used
instead of querying again. The web is only accessed for information
that is missing, so after one complete run --reuse needs no web access.

Important Note
---------------------------------
Without an LD reference panel, (b) cannot be computed. This script
therefore only offers option (b) if you supply an LD file (see the
bottom) or a ld link token (via the --ldlink-token option). Without that file or the token you only get (a), with an explicit
warning that this is a conservative upper bound.

API token registration: https://ldlink.nih.gov/apiaccess

Default candidate gene list (43 genes, channel/transporter families)
---------------------------------------------------------------------
SCN1A-SCN11A, SLC9A1-SLC9A9, SLC8A1-3, ATP1A1-3, ATP1B1-3, TRPM7,
TRPC1-7, TRPV1-6 (see DEFAULT_GENES below). Override with
--genes GENE1,GENE2,... for a custom list.

Note: SCN6A and SCN7A historically refer to the same locus
(the HGNC symbol is SCN7A); if both are given, mygene.info may return
the same coordinates for both -- this script reports that explicitly.

Usage
-----
python lithium.py --outdir out --sumstats GCST90027158_buildGRCh38.tsv.gz
python lithium.py --outdir out --sumstats GCST90027158_buildGRCh38.tsv.gz --ld clump.ld
python lithium.py --outdir out --sumstats ... --genes SCN1A,SCN2A,SLC9A1
python lithium.py --outdir out --sumstats ... --dbsnp /path/to/GCF_000001405.40.gz
	(use an existing local dbSNP copy instead of downloading it to --dbsnp-dir)
python lithium.py --outdir out --gwas-id GCST90027158
	(downloads the summary statistics from the GWAS Catalog into --sumstats-dir)
python lithium.py --outdir out --gwas-id GCST90027158 --zstd
	(as above, and re-compresses the download with zstd)
	-> results in out/GCST90027158/

Requirements: pandas, requests (pip install pandas requests); ~30 GB of disk
space for the dbSNP download (see --dbsnp-dir / --dbsnp); for zstd
compression either Python >= 3.14 or the zstandard package.
"""

import argparse
import bisect
import gzip
import hashlib
import io
import json
import os
import pickle
import re
import struct
import sys
import time
import zlib

import pandas as pd
import requests

try:  # Python >= 3.14: zstd in the standard library
	from compression import zstd as _zstd
except ImportError:  # older Python: pip install zstandard
	_zstd = None
	try:
		import zstandard as _zstandard
	except ImportError:
		_zstandard = None

# ---------------------------------------------------------------------
# 1. Default candidate gene list
# ---------------------------------------------------------------------
MARGIN_KB = 20

DEFAULT_GENES = (
	[f"SCN{i}A" for i in range(1, 12)]  # SCN1A ... SCN11A
	+ [f"SLC9A{i}" for i in range(1, 10)]  # SLC9A1 ... SLC9A9
	+ ["SLC8A1", "SLC8A2", "SLC8A3"]
	+ ["ATP1A1", "ATP1A2", "ATP1A3", "ATP1B1", "ATP1B2", "ATP1B3"]
	+ ["TRPM7"]
	+ [f"TRPC{i}" for i in range(1, 8)]  # TRPC1 ... TRPC7
	+ [f"TRPV{i}" for i in range(1, 7)]  # TRPV1 ... TRPV6
)

STANDARD_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}

RSID_PATTERN = re.compile(r"^rs\d+$")

GWAS_CATALOG_API = "https://www.ebi.ac.uk/gwas/rest/api/v2/studies"
GWAS_CATALOG_FTP = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
DEFAULT_ZSTD_LEVEL = 19
PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_SUMSTATS_DIR = os.path.join(PROJECT_DIR, "sumstats")

# dbSNP (GRCh38) as tabix-indexed VCF; chromosomes are named by RefSeq
# accession (NC_000001.11, ...). Used for the rs mapping (bulk download).
DBSNP_URL = "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz"
DEFAULT_DBSNP_DIR = os.path.join(PROJECT_DIR, "dbsnp")
LIFTOVER_CLUSTER_GAP = 1_000_000
# UCSC liftOver chain files (hg38 <-> hg19), stored next to dbSNP in
# --dbsnp-dir; the liftover itself is done locally.
UCSC_LIFTOVER = "https://hgdownload.soe.ucsc.edu/goldenPath"
CHAIN_URLS = {
	("grch38", "grch37"): f"{UCSC_LIFTOVER}/hg38/liftOver/hg38ToHg19.over.chain.gz",
	("grch37", "grch38"): f"{UCSC_LIFTOVER}/hg19/liftOver/hg19ToHg38.over.chain.gz",
}


# ---------------------------------------------------------------------
# 0. Storage of intermediate results
# ---------------------------------------------------------------------
def save_intermediate(obj, name, outdir, table=None):
	"""Saves `obj` as <outdir>/<name>.pkl. If `obj` is a DataFrame (or if
	`table` is given), the table is additionally saved as CSV."""
	pkl_path = os.path.join(outdir, f"{name}.pkl")
	with open(pkl_path, "wb") as fh:
		pickle.dump(obj, fh)
	if table is None and isinstance(obj, pd.DataFrame):
		table = obj
	if table is not None:
		table.to_csv(os.path.join(outdir, f"{name}.csv"), index=False)
	print(f"[intermediate result saved: {pkl_path}]", file=sys.stderr)


def load_intermediate(name, outdir):
	pkl_path = os.path.join(outdir, f"{name}.pkl")
	if not os.path.exists(pkl_path):
		return None
	with open(pkl_path, "rb") as fh:
		print(f"[intermediate result reused: {pkl_path}]", file=sys.stderr)
		return pickle.load(fh)


class WebCache:
	"""Results of online queries, stored as intermediate file
	<outdir>/web_<name>.json (query key -> result) and written after every
	new result. Stored results are always used; the web is only queried
	for keys not in the file yet. Delete the file to query everything
	again."""

	def __init__(self, outdir, name):
		self.path = os.path.join(outdir, f"web_{name}.json")
		self.data = {}
		if os.path.exists(self.path):
			with open(self.path) as fh:
				self.data = json.load(fh)

	def __contains__(self, key):
		return key in self.data

	def __getitem__(self, key):
		return self.data[key]

	def update(self, items):
		self.data.update(items)
		tmp = self.path + ".tmp"
		with open(tmp, "w") as fh:
			json.dump(self.data, fh)
		os.replace(tmp, self.path)

	def __setitem__(self, key, value):
		self.update({key: value})


def step_fingerprint(name, outdir):
	"""md5 of a saved step result; used as input signature of later steps,
	so that these are recomputed whenever an earlier step changed."""
	return file_md5(os.path.join(outdir, f"{name}.pkl"))


def run_step(name, func, outdir, reuse=False, to_table=None, params=None, legacy_ok=True, valid=None):
	"""Runs a step and saves its result. With `reuse=True`, a previously
	saved result of the same step is reused instead, but only if it was
	computed from the same inputs: `params` (a JSON-serialisable dict of the
	options and upstream fingerprints the step depends on) is stored in
	<outdir>/<name>.params.json and must match. Results without such a file
	(from older versions of this script) are reused, and their params file
	written, if `legacy_ok`; otherwise they are recomputed. `valid`
	optionally checks a reused result (e.g. that a file it names exists).
	`to_table` converts a non-DataFrame result into a table for the CSV."""
	params = json.loads(json.dumps(params or {}))  # normalise (tuples -> lists etc.)
	params_path = os.path.join(outdir, f"{name}.params.json")
	pkl_exists = os.path.exists(os.path.join(outdir, f"{name}.pkl"))
	if reuse and pkl_exists:
		saved = None
		if os.path.exists(params_path):
			with open(params_path) as fh:
				saved = json.load(fh)
		legacy = saved is None and legacy_ok
		if saved == params or legacy:
			obj = load_intermediate(name, outdir)
			if valid is None or valid(obj):
				if legacy:
					with open(params_path, "w") as fh:
						json.dump(params, fh, indent=1)
				return obj
			print(f"[{name}: saved result is no longer valid; recomputing]", file=sys.stderr)
		else:
			print(f"[{name}: saved result was computed from different inputs; recomputing]", file=sys.stderr)
	obj = func()
	save_intermediate(obj, name, outdir, table=to_table(obj) if to_table else None)
	with open(params_path, "w") as fh:
		json.dump(params, fh, indent=1)
	return obj


# ---------------------------------------------------------------------
# 1a. Download of summary statistics from the GWAS Catalog
# ---------------------------------------------------------------------
def gwas_catalog_study_url(gwas_id):
	"""Returns the FTP folder of a study's summary statistics. Uses the GWAS
	Catalog REST API; falls back to the FTP naming scheme (folders of 1000
	accessions, e.g. GCST90027001-GCST90028000/GCST90027158)."""
	try:
		resp = requests.get(f"{GWAS_CATALOG_API}/{gwas_id}", timeout=60)
		if resp.ok:
			study = resp.json()
			if not study.get("full_summary_stats_available", True):
				raise RuntimeError(f"{gwas_id}: no full summary statistics available in the GWAS Catalog.")
			if study.get("full_summary_stats"):
				return study["full_summary_stats"].replace("http://", "https://").rstrip("/")
	except requests.RequestException as e:
		print(f"WARNING: GWAS Catalog API not reachable ({e}); using FTP naming scheme.", file=sys.stderr)
	digits = gwas_id[4:]
	n = int(digits)
	lo = (n - 1) // 1000 * 1000 + 1
	return f"{GWAS_CATALOG_FTP}/GCST{lo:0{len(digits)}d}-GCST{lo + 999:0{len(digits)}d}/{gwas_id}"


def list_ftp_folder(url):
	"""Lists the file names in an FTP folder (via its HTTPS index page)."""
	resp = requests.get(url + "/", timeout=60)
	resp.raise_for_status()
	return [h for h in re.findall(r'href="([^"?/][^"]*)"', resp.text)]


def read_md5sums(url):
	"""Reads md5sum.txt of an FTP folder into a dict file name -> md5 (empty if absent)."""
	resp = requests.get(url + "/md5sum.txt", timeout=60)
	if not resp.ok:
		return {}
	return {name.strip().lstrip("*"): md5 for md5, name in (l.split(None, 1) for l in resp.text.splitlines() if l.strip())}


def file_md5(path, blocksize=1 << 20):
	md5 = hashlib.md5()
	with open(path, "rb") as fh:
		for block in iter(lambda: fh.read(blocksize), b""):
			md5.update(block)
	return md5.hexdigest()


def build_from_name(name):
	"""Genome build of a summary-statistics file from its name (harmonised
	*.h.tsv files are always GRCh38); None if it cannot be derived."""
	if re.search(r"\.h\.tsv", name):
		return "grch38"
	m = re.search(r"GRCh(37|38)", name, re.IGNORECASE) or re.search(r"[Bb]uild(37|38)", name)
	return f"grch{m.group(1)}" if m else None


def local_gwas_sumstats(gwas_id, sumstats_dir):
	"""Finds an earlier download of study `gwas_id` in <sumstats_dir>/<gwas_id>/
	without web access: prefers the zstd copy, then GCST-named and gzipped
	files (interrupted downloads, *.part, are ignored). Returns its path,
	or None."""
	target_dir = os.path.join(sumstats_dir, gwas_id)
	files = [
		f for f in (os.listdir(target_dir) if os.path.isdir(target_dir) else [])
		if re.search(r"\.(tsv|txt|csv)(\.gz|\.zst)?$", f) and not re.search(r"readme|md5sum", f, re.IGNORECASE)
	]
	if not files:
		return None
	name = min(files, key=lambda f: (not f.endswith(".zst"), not f.startswith(gwas_id), not f.endswith(".gz"), f))
	return os.path.join(target_dir, name)


def select_sumstats_file(study_url):
	"""Chooses the summary-statistics file of a study: the submitted file
	(e.g. GCST90027158_buildGRCh38.tsv.gz) if present, otherwise the
	harmonised file (harmonised/*.h.tsv.gz, always GRCh38). Among submitted
	files, standard GCST-named files are preferred over author-named ones,
	and gzipped over uncompressed. Returns (url, file name, md5 or None,
	build or None)."""
	gwas_id = study_url.rstrip("/").rsplit("/", 1)[-1]
	files = [
		f for f in list_ftp_folder(study_url)
		if re.search(r"\.(tsv|txt|csv)(\.gz)?$", f) and not re.search(r"readme|md5sum", f, re.IGNORECASE)
	]
	if files:
		name = min(files, key=lambda f: (not f.startswith(gwas_id), not f.endswith(".gz"), f))
		return f"{study_url}/{name}", name, read_md5sums(study_url).get(name), build_from_name(name)
	harmonised_url = f"{study_url}/harmonised"
	files = [f for f in list_ftp_folder(harmonised_url) if f.endswith(".h.tsv.gz")]
	if not files:
		raise RuntimeError(f"No summary-statistics file found in {study_url}")
	name = files[0]
	return f"{harmonised_url}/{name}", name, read_md5sums(harmonised_url).get(name), "grch38"


def download_file(url, path, md5=None, resume=True):
	"""Downloads `url` to `path` via a temporary <path>.part file, with a
	progress indicator. An interrupted download is resumed (HTTP range
	request) if `resume` is set and the server supports it. The raw bytes
	are stored as served (no transparent decompression), so that `md5`
	(if given) applies to exactly what is stored; a mismatch raises."""
	part = path + ".part"
	done = os.path.getsize(part) if resume and os.path.exists(part) else 0
	headers = {"Range": f"bytes={done}-"} if done else {}
	print(f"Downloading {url} -> {path}" + (f" (resuming at {done / 1e6:,.0f} MB)" if done else ""), file=sys.stderr)
	with requests.get(url, stream=True, timeout=300, headers=headers) as resp:
		if resp.status_code == 416:  # range not satisfiable: .part already complete
			resp.close()
		else:
			resp.raise_for_status()
			if done and resp.status_code != 206:  # server ignored the range: start over
				done = 0
			total = done + int(resp.headers.get("Content-Length", 0))
			with open(part, "ab" if done else "wb") as fh:
				for block in iter(lambda: resp.raw.read(1 << 20, decode_content=False), b""):
					fh.write(block)
					done += len(block)
					if total:
						print(f"\r {done / 1e6:,.0f}/{total / 1e6:,.0f} MB", end="", file=sys.stderr)
	print(file=sys.stderr)
	if md5 is not None and file_md5(part) != md5:
		os.remove(part)
		raise RuntimeError(f"md5 checksum mismatch for downloaded file {part} "
			f"(expected {md5}); the download may be incomplete -- please retry.")
	os.replace(part, path)


def compress_zstd(src, dst, level=DEFAULT_ZSTD_LEVEL, threads=0, blocksize=1 << 24):
	"""Re-compresses `src` (plain, gzip or zstd) to zstd file `dst`, streaming,
	via a temporary .part file."""
	part = dst + ".part"
	print(f"Compressing {src} -> {dst} (zstd level {level})...", file=sys.stderr)
	with open_compressed(src, "rb") as fin, zstd_open(part, "wb", level=level, threads=threads) as fout:
		done = 0
		for block in iter(lambda: fin.read(blocksize), b""):
			fout.write(block)
			done += len(block)
			print(f"\r {done / 1e6:,.0f} MB (uncompressed) written", end="", file=sys.stderr)
	print(file=sys.stderr)
	os.replace(part, dst)
	print(f" {os.path.getsize(src) / 1e6:,.1f} MB -> {os.path.getsize(dst) / 1e6:,.1f} MB", file=sys.stderr)


def zstd_target_name(name):
	"""File name of the zstd version: replaces .gz/.bgz or appends .zst."""
	return re.sub(r"\.(b?gz|zst)$", "", name) + ".zst"


def download_gwas_sumstats(gwas_id, sumstats_dir, zstd_level=None, keep_download=False):
	"""Provides the summary statistics of GWAS Catalog study `gwas_id`
	(e.g. GCST90027158) in <sumstats_dir>/<gwas_id>/. A file already
	present there is used as is, without web access; only if there is none
	is the study downloaded (verified against md5sum.txt; an interrupted
	download is resumed).

	With `zstd_level` set, the file is re-compressed to zstd
	(<name>.tsv.zst) and the original is removed unless `keep_download` is
	set. A sidecar <name>.tsv.zst.json records the source file and the md5
	of the zstd file. An existing zstd file is always preferred (also
	without `zstd_level`). Returns a dict with the local path, source URL
	(None for a local file) and genome build (None if it cannot be derived
	from the file name)."""
	gwas_id = gwas_id.strip().upper()
	if not re.match(r"^GCST\d+$", gwas_id):
		raise ValueError(f"Not a valid GWAS Catalog accession: {gwas_id} (expected e.g. GCST90027158)")
	target_dir = os.path.join(sumstats_dir, gwas_id)
	url, md5 = None, None
	path = local_gwas_sumstats(gwas_id, sumstats_dir)
	if path:
		print(f"Summary statistics already present: {path}", file=sys.stderr)
		name = os.path.basename(path)
	else:
		study_url = gwas_catalog_study_url(gwas_id)
		url, name, md5, _ = select_sumstats_file(study_url)
		os.makedirs(target_dir, exist_ok=True)
		path = os.path.join(target_dir, name)
		download_file(url, path, md5)
	result = {"gwas_id": gwas_id, "path": path, "url": url, "md5": md5, "build": build_from_name(name)}

	if zstd_level is None or path.endswith(".zst"):
		return result
	zst_path = os.path.join(target_dir, zstd_target_name(name))
	compress_zstd(path, zst_path, level=zstd_level)
	with open(zst_path + ".json", "w") as fh:
		json.dump({"source_url": url, "source_file": name, "source_md5": md5, "zst_md5": file_md5(zst_path)}, fh, indent=1)
	if not keep_download:
		os.remove(path)
	return {**result, "path": zst_path}


# ---------------------------------------------------------------------
# 1b. Gene coordinates
# ---------------------------------------------------------------------
def fetch_gene_coordinates(gene_symbols, outdir, margin_kb=MARGIN_KB, build="grch38"):
	"""Retrieves coordinates via mygene.info (public REST API, no key
	required). Batches all genes into 1 request. Source: https://mygene.info/v3/query
	(POST). Supports both GRCh38 (field 'genomic_pos', default) and
	GRCh37/hg19 (field 'genomic_pos_hg19') -- needed because older GWAS files
	(e.g. Kunkle 2019, Wightman 2021) are based on GRCh37, whereas newer ones
	(Bellenguez 2022, the 2026 consensus) use GRCh38.
	The mygene.info hits (both builds) are stored per gene symbol in
	<outdir>/web_mygene.json; only genes not stored yet are queried."""
	field = "genomic_pos" if build == "grch38" else "genomic_pos_hg19"
	cache = WebCache(outdir, "mygene")
	missing = [g for g in dict.fromkeys(gene_symbols) if g not in cache]
	if missing:
		print(f"Looking up coordinates for {len(missing)} genes via mygene.info...", file=sys.stderr)
		resp = requests.post(
			"https://mygene.info/v3/query",
			data={
				"q": ",".join(missing),
				"scopes": "symbol",
				"fields": "genomic_pos,genomic_pos_hg19,symbol",
				"species": "human",
			},
			timeout=60,
		)
		resp.raise_for_status()
		found = {g: [] for g in missing}
		for hit in resp.json():
			if not hit.get("notfound"):
				found.setdefault(hit.get("query"), []).append(hit)
		cache.update(found)
	else:
		print(f"Gene coordinates taken from {cache.path} (no web access).", file=sys.stderr)
	hits = [hit for g in gene_symbols for hit in cache[g] or [{"query": g, "notfound": True}]]

	genes = {}
	seen_regions = {}
	not_found, ambiguous = [], []
	for hit in hits:
		query = hit.get("query")
		if hit.get("notfound") or field not in hit:
			not_found.append(query)
			continue
		pos = hit[field]
		if isinstance(pos, list):
			candidates = [p for p in pos if str(p.get("chr")) in STANDARD_CHROMS]
			if not candidates:
				not_found.append(query)
				continue
			pos = candidates[0]
			if len(candidates) > 1:
				ambiguous.append(query)
		chrom = str(pos["chr"])
		start, end = pos["start"], pos["end"]
		genes[query] = {
			"chrom": chrom, "start": start, "end": end,
			"start_m": start - margin_kb * 1000,
			"end_m": end + margin_kb * 1000,
		}
		region_key = (chrom, start, end)
		seen_regions.setdefault(region_key, []).append(query)

	if not_found:
		print(f"WARNING: no coordinates found for: {not_found}", file=sys.stderr)
	if ambiguous:
		print(f"WARNING: multiple loci found for: {ambiguous} (first standard chromosome used)", file=sys.stderr)
	duplicates = {genes_: syms for genes_, syms in seen_regions.items() if len(syms) > 1}
	if duplicates:
		print(f"WARNING: identical coordinates for multiple symbols (possibly the same gene/alias): {list(duplicates.values())}", file=sys.stderr)

	print(f"\n{len(genes)}/{len(gene_symbols)} gene coordinates retrieved successfully.\n", file=sys.stderr)
	return genes


def genes_to_table(genes):
	return pd.DataFrame([{"gene": g, **c} for g, c in genes.items()])


# ---------------------------------------------------------------------
# 2. Flexible column detection (GWAS Catalog files do not always use
#    exactly the same column names; this covers the most common
#    variants, including the 'hm_' (harmonised) prefix variant).
# ---------------------------------------------------------------------
COLUMN_ALIASES = {
	"chrom": ["chromosome", "chr", "hm_chrom", "#chrom", "chr_name"],
	"pos": ["base_pair_location", "bp", "pos", "hm_pos", "position", "chr_position"],
	"rsid": ["variant_id", "rsid", "hm_rsid", "snp", "rs_id", "markername", "marker_name", "marker", "snpid", "id"],
	"pval": ["p_value", "pval", "p", "pvalue"],
	"effect_allele": ["effect_allele", "hm_effect_allele", "a1", "ea"],
	"other_allele": ["other_allele", "hm_other_allele", "a2", "oa", "nea"],
	"beta": ["beta", "hm_beta", "b"],
	"se": ["standard_error", "se", "beta_se"],
	"or": ["odds_ratio", "hm_odds_ratio", "or"],
	"eaf": ["effect_allele_frequency", "hm_effect_allele_frequency", "eaf", "maf"],
}


def detect_columns(header_cols):
	header_lower = {c.lower(): c for c in header_cols}
	mapping = {}
	for std_name, aliases in COLUMN_ALIASES.items():
		for alias in aliases:
			if alias in header_lower:
				mapping[std_name] = header_lower[alias]
				break
	missing = [k for k in ("chrom", "pos", "pval") if k not in mapping]
	if missing:
		raise ValueError(
			f"Could not find required columns: {missing}. "
			f"Columns found in file: {list(header_cols)}"
		)
	return mapping


def detect_compression(path):
	"""Detects gzip (magic number 1f 8b) or zstd (magic number 28 b5 2f fd)
	based on the first bytes, regardless of the file name/extension. This
	catches cases where a browser stripped the suffix from the file name
	while the content is still compressed. Returns 'gzip', 'zstd' or None."""
	with open(path, "rb") as fh:
		magic = fh.read(4)
	if magic[:2] == b"\x1f\x8b":
		return "gzip"
	if magic == b"\x28\xb5\x2f\xfd":
		return "zstd"
	return None


def zstd_open(path, mode, level=DEFAULT_ZSTD_LEVEL, threads=0):
	"""Opens a zstd file for reading ('rb'/'rt') or writing ('wb'), using the
	standard library (Python >= 3.14) or the zstandard package."""
	writing = mode.startswith("w")
	if _zstd is not None:
		if not writing:
			return _zstd.open(path, mode)
		options = {
			_zstd.CompressionParameter.compression_level: level,
			_zstd.CompressionParameter.checksum_flag: 1,
			_zstd.CompressionParameter.nb_workers: threads or os.cpu_count() or 1,
		}
		return _zstd.open(path, mode, options=options)
	if _zstandard is None:
		raise RuntimeError("zstd support requires Python >= 3.14 or the zstandard package (pip install zstandard)")
	if not writing:
		return _zstandard.open(path, mode)
	cctx = _zstandard.ZstdCompressor(level=level, threads=threads or -1, write_checksum=True)
	return _zstandard.open(path, mode, cctx=cctx)


def open_compressed(path, mode="rt"):
	"""Opens a plain, gzip- or zstd-compressed file for reading."""
	path = str(path)
	compression = detect_compression(path)
	if compression == "gzip":
		return gzip.open(path, mode)
	if compression == "zstd":
		return zstd_open(path, mode)
	return open(path, mode)


def extract_gene_regions(sumstats_path, genes, margin_kb=MARGIN_KB, chunksize=500_000):
	"""Reads the (large) summary-statistics file in chunks and keeps only
	the rows that fall within one of the candidate gene regions."""
	print(f"Extracting SNPs in {len(genes)} genes (margin +/-{margin_kb}kb)...", file=sys.stderr)
	with open_compressed(sumstats_path) as fh:
		header_line = fh.readline().strip("\n")
	sep = "\t" if "\t" in header_line else r"\s+"
	header_cols = header_line.split("\t") if sep == "\t" else header_line.split()
	colmap = detect_columns(header_cols)
	print(f"Columns detected: {colmap}", file=sys.stderr)

	keep_chunks = []
	# Decompression is done by open_compressed (gzip/zstd/plain), so pandas
	# reads a plain text stream.
	fh = open_compressed(sumstats_path)
	reader = pd.read_csv(
		fh, sep=sep, chunksize=chunksize, low_memory=False,
		dtype={colmap["chrom"]: str},
	)
	n_rows_scanned = 0
	for chunk in reader:
		n_rows_scanned += len(chunk)
		chunk[colmap["chrom"]] = chunk[colmap["chrom"]].astype(str).str.replace("chr", "", case=False)
		for gene, coords in genes.items():
			mask = (
				(chunk[colmap["chrom"]] == coords["chrom"])
				& (chunk[colmap["pos"]] >= coords["start_m"])
				& (chunk[colmap["pos"]] <= coords["end_m"])
			)
			if mask.any():
				sub = chunk.loc[mask].copy()
				sub["gene"] = gene
				keep_chunks.append(sub)
		print(f"\r{n_rows_scanned:,} rows scanned...", end="", file=sys.stderr)
	fh.close()
	print(file=sys.stderr)

	if not keep_chunks:
		raise RuntimeError(
			"No variants found within the given gene regions. "
			"Check that the file is on the build given by --build (GRCh38 vs GRCh37/hg19) "
			"and that the chromosome notation matches (e.g. '2' vs 'chr2')."
		)
	result = pd.concat(keep_chunks, ignore_index=True)
	result = result.rename(columns={v: k for k, v in colmap.items()})
	if "rsid" not in result.columns:
		print("WARNING: no rsID/variant ID column recognised in this file -- "
			"generating a substitute ID from chromosome+position "
			"(and alleles if available).", file=sys.stderr)
		if "effect_allele" in result.columns and "other_allele" in result.columns:
			result["rsid"] = (result["chrom"].astype(str) + "_" + result["pos"].astype(str)
				+ "_" + result["effect_allele"].astype(str) + "_" + result["other_allele"].astype(str))
		else:
			result["rsid"] = result["chrom"].astype(str) + "_" + result["pos"].astype(str)
	result["pval"] = pd.to_numeric(result["pval"], errors="coerce")
	result = result.sort_values("pval", ignore_index=True)
	print(f"\n{len(result)} SNPs extracted.\n", file=sys.stderr)
	return result


# ---------------------------------------------------------------------
# 3. Results per gene
# ---------------------------------------------------------------------
def summarize_per_gene(results):
	"""One row per gene: number of SNPs and the top SNP (lowest p-value) with
	effect direction based on OR or beta."""
	rows = []
	for gene, sub in results.groupby("gene"):
		top = sub.sort_values("pval").iloc[0]
		row = {
			"gene": gene, "n_snps": len(sub), "top_rsid": top.get("rsid", "?"),
			"chrom": top["chrom"], "pos": int(top["pos"]), "pval": top["pval"],
			"effect": None, "effect_type": None, "direction": None,
		}
		if "or" in top.index and pd.notna(top["or"]):
			row.update(effect=float(top["or"]), effect_type="OR")
			row["direction"] = "risk" if row["effect"] > 1 else "protective"
		elif "beta" in top.index and pd.notna(top["beta"]):
			row.update(effect=float(top["beta"]), effect_type="beta")
			row["direction"] = "risk" if row["effect"] > 0 else "protective"
		rows.append(row)
	return pd.DataFrame(rows)


def print_per_gene(summary):
	direction_text = {
		"risk": "cases carry this allele MORE OFTEN (risk allele)",
		"protective": "cases carry this allele LESS OFTEN (protective allele)",
	}
	print("=" * 70)
	print("RESULTS PER GENE")
	print("=" * 70)
	for _, row in summary.iterrows():
		print(f"\n{row['gene']}: {row['n_snps']} SNPs tested")
		location = f"{row['top_rsid']} (chr{row['chrom']}:{row['pos']}) p = {row['pval']:.3e}"
		if row["effect_type"] == "OR":
			print(f" Top SNP: {location} OR = {row['effect']:.3f} [{direction_text[row['direction']]}]")
		elif row["effect_type"] == "beta":
			print(f" Top SNP: {location} beta = {row['effect']:.4f} [{direction_text[row['direction']]}]")
		else:
			print(f" Top SNP: {location} (no OR/beta column found)")


# ---------------------------------------------------------------------
# 4. Bonferroni thresholds
# ---------------------------------------------------------------------
def naive_bonferroni(n_tests, alpha=0.05):
	return alpha / n_tests


def ld_clumped_bonferroni(results_df, ld_path, r2_threshold=0.2, alpha=0.05):
	"""Requires an LD file with columns: SNP_A, SNP_B, R2
	(e.g. output of `plink --r2 --ld-window-r2 0 --out clump`,
	or converted LDlink output). Performs a simple greedy clumping:
	sort by p-value, take the most significant SNP as the 'index'
	signal, remove all SNPs with R2 > threshold to it, repeat.
	The number of remaining index SNPs = effective number of
	independent tests.
	"""
	with open_compressed(ld_path) as fh:
		ld = pd.read_csv(fh, sep=r"\s+")
	ld.columns = [c.upper() for c in ld.columns]
	remaining = results_df["rsid"].tolist()
	ordered = results_df.sort_values("pval")["rsid"].tolist()
	remaining_set = set(remaining)
	n_independent = 0
	while ordered:
		top = ordered.pop(0)
		if top not in remaining_set:
			continue
		n_independent += 1
		remaining_set.discard(top)
		linked = ld.loc[
			((ld["SNP_A"] == top) | (ld["SNP_B"] == top)) & (ld["R2"] > r2_threshold),
			["SNP_A", "SNP_B"],
		]
		for _, row in linked.iterrows():
			other = row["SNP_B"] if row["SNP_A"] == top else row["SNP_A"]
			remaining_set.discard(other)
		ordered = [s for s in ordered if s in remaining_set]
	return alpha / n_independent, n_independent


def ldproxy_query(query_var, token, population, r2_threshold, window, genome_build="grch38"):
	"""1 live call to the LDlink LDproxy API: returns all variants within
	the given window around `query_var` with R2 > r2_threshold, as a set
	of (chrom, pos) tuples (instead of rsIDs -- so this also works
	correctly if the summary-statistics file uses chrom_pos_ref_alt-style
	IDs instead of rsIDs, as some GWAS Catalog files do).
	`query_var` may be an rsID OR a coordinate string 'chrN:pos'.
	Source: https://ldlink.nih.gov/?tab=apiaccess (LDproxy module).
	Returns None on error (e.g. variant not in the 1000G reference
	panel) -- that variant is then counted as its own, independent
	signal (conservative: in the worst case this adds one extra test,
	making the Bonferroni threshold slightly stricter than strictly
	necessary, never more lenient). Transport errors raise (see
	ldproxy_cached)."""
	url = "https://ldlink.nih.gov/LDlinkRest/ldproxy"
	params = {
		"var": query_var, "pop": population, "r2_d": "r2",
		"window": window, "genome_build": genome_build, "token": token,
	}
	resp = requests.get(url, params=params, timeout=30)
	text = resp.text
	if "error" in text.lower()[:200] or "RS_Number" not in text:
		print(f" [LDlink warning for {query_var}]: {text[:200].strip()}", file=sys.stderr)
		return None
	df = pd.read_csv(io.StringIO(text), sep="\t")
	df["R2"] = pd.to_numeric(df["R2"], errors="coerce")
	matched = df.loc[df["R2"] > r2_threshold, ["Coord", "R2", "RS_Number"]]
	# 'Coord' is formatted as 'chr15:50701814' -- parse to (chrom, pos)
	# position tuples so matching works regardless of whether the
	# summary-stats file uses rsIDs or chrom_pos_ref_alt-style IDs.
	positions = set()
	for _, row in matched.iterrows():
		coord = str(row["Coord"])
		m = re.match(r"chr(\w+):(\d+)", coord)
		if m:
			pos_tuple = (m.group(1), int(m.group(2)))
			positions.add(pos_tuple)
			rsid_label = row["RS_Number"] if pd.notna(row["RS_Number"]) else "?"
			print(f" [LDlink: {query_var} <-> {coord} ({rsid_label}) R2={row['R2']:.3f}]", file=sys.stderr)
	if not positions:
		print(f" [LDlink: 0 linked variants found for {query_var} (out of {len(df)} rows in window)]", file=sys.stderr)
	return positions


def ldproxy_cached(cache, query_var, token, population, r2_threshold, window, genome_build, pause):
	"""ldproxy_query with its results stored in `cache` (WebCache): a stored
	result is used without web access. LDlink's own error answers (e.g.
	variant not in the reference panel) are stored too; transport errors
	are not, so these queries are retried in the next run."""
	key = f"{genome_build}|{population}|{window}|{r2_threshold}|{query_var}"
	if key in cache:
		stored = cache[key]
		return None if stored is None else {tuple(p) for p in stored}
	try:
		positions = ldproxy_query(query_var, token, population, r2_threshold, window, genome_build=genome_build)
	except Exception as e:
		print(f" [LDlink error for {query_var}]: {type(e).__name__}: {e}", file=sys.stderr)
		return None
	time.sleep(pause)
	cache[key] = None if positions is None else sorted([c, p] for c, p in positions)
	return positions


def ld_clumped_bonferroni_live(results_df, token, outdir, r2_threshold=0.2, window=500_000,
		population="CEU+TSI+FIN+GBR+IBS", pause=0.5, alpha=0.05, genome_build="grch38"):
	"""Same clumping principle as ld_clumped_bonferroni, but retrieves the
	LD information live via the LDlink API instead of from a pre-supplied
	file. Works per gene (each gene region is small enough to fit within
	1 LDproxy window). Prints the number of independent signals per gene.

	Every LDlink result is stored in <outdir>/web_ldlink.json right after
	its query (see ldproxy_cached). After an interruption (sleep mode,
	power failure, network hiccup) a restart replays the stored results
	without web access and resumes at the first SNP not queried yet -- even
	in the middle of a gene. The same makes recomputing this step with
	--reuse possible without web access."""
	print("[LD clumping module: position-based matching active (fix for non-rsID files)]", file=sys.stderr)
	cache = WebCache(outdir, "ldlink")
	per_gene = {}
	for gene, sub in results_df.groupby("gene"):
		# Lookup from (chrom, pos) -> our own variant ID, and the reverse.
		# This makes matching of LDlink results independent of whether
		# the file uses rsIDs or chrom_pos_ref_alt-style IDs.
		id_to_pos = dict(zip(sub["rsid"], zip(sub["chrom"].astype(str), sub["pos"].astype(int))))
		pos_to_id = {v: k for k, v in id_to_pos.items()}

		ordered = sub.sort_values("pval")["rsid"].tolist()
		remaining = set(ordered)
		n_independent = 0
		while ordered:
			top = ordered.pop(0)
			if top not in remaining:
				continue
			n_independent += 1
			remaining.discard(top)

			if str(top).startswith("rs"):
				query_var = top
			else:
				chrom, pos = id_to_pos[top]
				query_var = f"chr{chrom}:{pos}"

			linked_positions = ldproxy_cached(cache, query_var, token, population, r2_threshold, window, genome_build, pause)
			if linked_positions:
				linked_ids = {pos_to_id[p] for p in linked_positions if p in pos_to_id}
				remaining -= linked_ids
				ordered = [s for s in ordered if s in remaining]

		per_gene[gene] = n_independent
		print(f" {gene}: {len(sub)} SNPs -> {n_independent} independent signals", file=sys.stderr)

	n_total_independent = sum(per_gene.values())
	return alpha / n_total_independent, n_total_independent, per_gene


def compute_thresholds(results, outdir, ld_path=None, ldlink_token=None, build="grch38", alpha=0.05):
	"""Computes the naive and (if possible) the LD-clumped threshold.
	Returns a dict with the thresholds and the number of (independent) tests."""
	n_total = len(results)
	thresholds = {
		"alpha": alpha, "n_snps": n_total, "naive": naive_bonferroni(n_total, alpha),
		"ld_method": None, "n_independent": None, "ld": None, "per_gene_independent": None,
	}
	if ldlink_token:
		print("\nLive LD-clumping via LDlink API (results stored in web_ldlink.json; this may take several minutes)...", file=sys.stderr)
		ld_thresh, n_indep, per_gene_n = ld_clumped_bonferroni_live(
			results, ldlink_token, outdir, alpha=alpha, genome_build=build,
		)
		thresholds.update(ld_method="ldlink", ld=ld_thresh, n_independent=n_indep, per_gene_independent=per_gene_n)
	elif ld_path:
		ld_thresh, n_indep = ld_clumped_bonferroni(results, ld_path, alpha=alpha)
		thresholds.update(ld_method="ld_file", ld=ld_thresh, n_independent=n_indep)
	return thresholds


def thresholds_to_table(thresholds):
	return pd.DataFrame([{k: v for k, v in thresholds.items() if k != "per_gene_independent"}])


def print_thresholds(thresholds):
	print("\n" + "=" * 70)
	print("BONFERRONI THRESHOLDS")
	print("=" * 70)
	print(f"\n1) NAIVE ({thresholds['alpha']} / {thresholds['n_snps']} SNPs) alpha = {thresholds['naive']:.3e}")
	print(" -> Conservative UPPER BOUND: ignores LD, hence too strict.")
	if thresholds["ld"] is not None:
		suffix = " in total" if thresholds["ld_method"] == "ldlink" else ""
		print(f"\n2) LD-CLUMPED ({thresholds['alpha']} / {thresholds['n_independent']} independent signals{suffix}) alpha = {thresholds['ld']:.3e}")
		print(" -> Methodologically correct threshold for this candidate gene analysis.")
	else:
		print("\n2) LD-CLUMPED threshold: NOT COMPUTED (no --ld or --ldlink-token given)")
		print(" See the docstring at the top of this script for how to provide one.")


# ---------------------------------------------------------------------
# 5. Conversion to rs numbers (mapped on GRCh38 via dbSNP) and
#    hg19 (GRCh37) coordinates
# ---------------------------------------------------------------------
def position_clusters(positions, gap=LIFTOVER_CLUSTER_GAP):
	"""Groups sorted positions into (start, end) spans separated by more
	than `gap` bp (one span per gene or gene cluster)."""
	spans = []
	for pos in sorted(set(positions)):
		if spans and pos - spans[-1][1] <= gap:
			spans[-1][1] = pos
		else:
			spans.append([pos, pos])
	return spans


def published_md5(url):
	"""md5 published for `url`: in <url>.md5 (NCBI) or otherwise in the
	md5sum.txt of its folder (UCSC); None if neither is available."""
	resp = requests.get(url + ".md5", timeout=60)
	if resp.ok and re.match(r"^[0-9a-f]{32}\b", resp.text.strip()):
		return resp.text.split()[0]
	folder, name = url.rsplit("/", 1)
	return read_md5sums(folder).get(name)


def ensure_reference_file(url, path):
	"""Provides reference file `url` at `path`: a file already present there
	is used as is, without web access (an interrupted download is only
	present as <path>.part); otherwise it is downloaded once, verified
	against the published md5, and reused by later runs and other
	studies. An interrupted download is resumed."""
	if not os.path.exists(path):
		download_file(url, path, published_md5(url))
	return path


def ensure_dbsnp(dbsnp_dir, url=DBSNP_URL):
	"""Bulk download of the dbSNP VCF (GRCh38, ~30 GB) and its tabix index
	to `dbsnp_dir` (see ensure_reference_file). Returns the local path of
	the VCF."""
	os.makedirs(dbsnp_dir, exist_ok=True)
	path = os.path.join(dbsnp_dir, url.rsplit("/", 1)[-1])
	if not os.path.exists(path):
		print(f"Bulk download of dbSNP ({url}, ~30 GB) -- this is done only once.", file=sys.stderr)
	ensure_reference_file(url, path)
	ensure_reference_file(url + ".tbi", path + ".tbi")
	return path


def ensure_chain(chain_dir, from_build, to_build):
	"""Downloads the UCSC liftOver chain file from_build -> to_build to
	`chain_dir` (see ensure_reference_file). Returns its local path."""
	url = CHAIN_URLS[(from_build, to_build)]
	os.makedirs(chain_dir, exist_ok=True)
	return ensure_reference_file(url, os.path.join(chain_dir, url.rsplit("/", 1)[-1]))


def ucsc_chrom(chrom):
	return "chrM" if chrom == "MT" else f"chr{chrom}"


def standard_chrom(name):
	chrom = re.sub(r"^chr", "", name)
	return "MT" if chrom == "M" else chrom


def read_chain_blocks(chain_path, chroms):
	"""Aligned blocks of a UCSC chain file for source chromosomes `chroms`:
	dict chrom -> [(score, t_start, t_end, q_chrom, q_start, q_strand, q_size)]
	(0-based, half-open; q_start on the q_strand). Only blocks mapping to
	a standard chromosome are kept."""
	wanted = {ucsc_chrom(c) for c in chroms}
	blocks, out = {}, None
	with gzip.open(chain_path, "rt") as fh:
		for line in fh:
			fields = line.split()
			if not fields:
				continue
			if fields[0] == "chain":
				# chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
				score, t_name, t = float(fields[1]), fields[2], int(fields[5])
				q_chrom, q_size, q_strand, q = standard_chrom(fields[7]), int(fields[8]), fields[9], int(fields[10])
				keep = t_name in wanted and q_chrom in STANDARD_CHROMS
				out = blocks.setdefault(standard_chrom(t_name), []) if keep else None
			elif out is not None:
				size = int(fields[0])
				out.append((score, t, t + size, q_chrom, q, q_strand, q_size))
				if len(fields) == 3:
					t += size + int(fields[1])
					q += size + int(fields[2])
	return blocks


def liftover(chroms, positions, chain_path):
	"""Converts (1-based) positions with a UCSC liftOver chain file, locally.
	A position covered by several chains is mapped by the highest-scoring
	one. Returns a list of (chrom, pos) tuples, or None where a position
	does not fall within an aligned block."""
	chroms = [str(c) for c in chroms]
	blocks = read_chain_blocks(chain_path, set(chroms))
	lifted, best = [None] * len(chroms), [None] * len(chroms)
	by_chrom = {}
	for idx, (chrom, pos) in enumerate(zip(chroms, positions)):
		by_chrom.setdefault(chrom, []).append((int(pos) - 1, idx))
	for chrom, items in by_chrom.items():
		items.sort()
		starts = [x for x, _ in items]
		for score, t_start, t_end, q_chrom, q_start, q_strand, q_size in blocks.get(chrom, []):
			for x, idx in items[bisect.bisect_left(starts, t_start):bisect.bisect_left(starts, t_end)]:
				if best[idx] is None or score > best[idx]:
					q = q_start + x - t_start
					if q_strand == "-":
						q = q_size - 1 - q
					lifted[idx], best[idx] = (q_chrom, q + 1), score
	return lifted


class TabixFile:
	"""Minimal tabix reader (no external dependencies): region queries on a
	bgzip-compressed, tabix-indexed file (<path> + <path>.tbi). `path` may
	also be an http(s) URL, in which case only the needed blocks are fetched
	via HTTP range requests."""

	def __init__(self, path):
		self.path = path
		self.remote = re.match(r"^https?://", path) is not None
		self._session = requests.Session() if self.remote else None
		self._fh = None if self.remote else open(path, "rb")
		index = self._read_all(path + ".tbi")
		self.refs = self._parse_index(gzip.decompress(index))

	def _read_all(self, path):
		if self.remote:
			resp = self._session.get(path, timeout=300)
			resp.raise_for_status()
			return resp.content
		with open(path, "rb") as fh:
			return fh.read()

	def _read_raw(self, offset, size):
		if self.remote:
			resp = self._session.get(self.path, headers={"Range": f"bytes={offset}-{offset + size - 1}"}, timeout=300)
			resp.raise_for_status()
			return resp.content
		self._fh.seek(offset)
		return self._fh.read(size)

	def close(self):
		if self._fh:
			self._fh.close()

	@staticmethod
	def _parse_index(data):
		"""Parses a (decompressed) .tbi index into a dict
		sequence name -> (bins: {bin: [(vbeg, vend), ...]}, linear index)."""
		magic, n_ref, _fmt, _cs, _cb, _ce, _meta, _skip, l_nm = struct.unpack_from("<4s8i", data, 0)
		if magic != b"TBI\x01":
			raise ValueError("Not a tabix index")
		names = [n.decode() for n in data[36:36 + l_nm].split(b"\0")[:n_ref]]
		off = 36 + l_nm
		refs = {}
		for name in names:
			(n_bin,) = struct.unpack_from("<i", data, off)
			off += 4
			bins = {}
			for _ in range(n_bin):
				bin_id, n_chunk = struct.unpack_from("<Ii", data, off)
				off += 8
				chunks = struct.unpack_from(f"<{2 * n_chunk}Q", data, off)
				off += 16 * n_chunk
				bins[bin_id] = list(zip(chunks[::2], chunks[1::2]))
			(n_intv,) = struct.unpack_from("<i", data, off)
			off += 4
			linear = struct.unpack_from(f"<{n_intv}Q", data, off)
			off += 8 * n_intv
			refs[name] = (bins, linear)
		return refs

	@staticmethod
	def _reg2bins(beg, end):
		"""Bins (UCSC/tabix binning scheme) overlapping [beg, end), 0-based."""
		end -= 1
		bins = [0]
		for shift, offset in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
			bins.extend(range(offset + (beg >> shift), offset + (end >> shift) + 1))
		return bins

	def _read_span(self, vbeg, vend):
		"""Decompressed data between two BGZF virtual offsets."""
		cbeg, ubeg = vbeg >> 16, vbeg & 0xFFFF
		cend, uend = vend >> 16, vend & 0xFFFF
		raw = self._read_raw(cbeg, cend - cbeg + (1 << 16))  # a BGZF block is <= 64 kB
		out, pos = [], 0
		while cbeg + pos <= cend and len(raw) - pos >= 18:
			bsize = struct.unpack_from("<H", raw, pos + 16)[0] + 1
			data = zlib.decompress(raw[pos:pos + bsize], 31)
			if cbeg + pos == cend:
				data = data[:uend]
			out.append(data)
			pos += bsize
		return b"".join(out)[ubeg:]

	def fetch(self, seqname, start, end):
		"""Yields the lines (as str) of records overlapping start..end
		(1-based, inclusive) on `seqname`. Records are pre-selected via the
		index; callers filter on the exact position themselves."""
		if seqname not in self.refs:
			return
		bins, linear = self.refs[seqname]
		beg = max(start - 1, 0)
		min_off = linear[min(beg >> 14, len(linear) - 1)] if linear else 0
		chunks = sorted(
			(max(vb, min_off), ve)
			for b in self._reg2bins(beg, end) for vb, ve in bins.get(b, [])
			if ve > min_off
		)
		merged = []
		for vb, ve in chunks:
			if merged and vb <= merged[-1][1]:
				merged[-1][1] = max(merged[-1][1], ve)
			else:
				merged.append([vb, ve])
		for vb, ve in merged:
			for line in self._read_span(vb, ve).decode().splitlines():
				if line and not line.startswith("#"):
					yield line


def dbsnp_seqnames(tabix):
	"""Maps standard chromosome names (1..22, X, Y, MT) to the sequence names
	used in the dbSNP VCF (RefSeq accessions such as NC_000001.11; plain
	names like '1' or 'chr1' are supported as well)."""
	mapping = {}
	for name in tabix.refs:
		m = re.match(r"^NC_0000(\d\d)\.\d+$", name)
		if m:
			n = int(m.group(1))
			chrom = {23: "X", 24: "Y"}.get(n, str(n))
		elif re.match(r"^NC_012920\.\d+$", name):
			chrom = "MT"
		else:
			chrom = re.sub(r"^chr", "", name, flags=re.IGNORECASE)
			chrom = "MT" if chrom == "M" else chrom
		if chrom in STANDARD_CHROMS:
			mapping.setdefault(chrom, name)
	return mapping


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def match_dbsnp(candidates, a1, a2):
	"""rs numbers among the dbSNP records `candidates` [(rsid, ref, alts)] at
	one position whose alleles match {a1, a2}, in either orientation (effect
	allele is not necessarily the alt allele) and, for SNVs, also on the
	opposite strand. Without alleles (a1 is None), only an unambiguous
	position match (a single rs number) is returned."""
	if a1 is None:
		ids = list(dict.fromkeys(rs for rs, _, _ in candidates))
		return ids if len(ids) == 1 else []
	pairs = [(a1, a2)]
	if len(a1) == 1 and len(a2) == 1:
		pairs.append((a1.translate(COMPLEMENT), a2.translate(COMPLEMENT)))
	ids = []
	for rs, ref, alts in candidates:
		alleles = {ref, *alts}
		for x, y in pairs:
			if (x == ref and y in alleles or y == ref and x in alleles) and x != y and rs not in ids:
				ids.append(rs)
	return ids


def lookup_rsids_dbsnp(chroms, positions, a1s, a2s, dbsnp_path):
	"""Looks up rs numbers for GRCh38 positions (+ alleles) in the local
	dbSNP VCF. Positions are queried per chromosome and position cluster
	(i.e. per candidate gene region), so only a small part of the file is
	read. Returns a list with a comma-separated rs number string (or None)
	per variant."""
	tabix = TabixFile(dbsnp_path)
	seqnames = dbsnp_seqnames(tabix)
	wanted = {}
	for c, p in zip(chroms, positions):
		if c is not None and p is not None:
			wanted.setdefault(str(c), set()).add(int(p))
	records = {}  # (chrom, pos) -> [(rsid, ref, alts)]
	for chrom, pos_set in wanted.items():
		if chrom not in seqnames:
			print(f"WARNING: chromosome {chrom} not found in {dbsnp_path}", file=sys.stderr)
			continue
		for start, end in position_clusters(pos_set):
			for line in tabix.fetch(seqnames[chrom], start, end):
				fields = line.split("\t", 5)
				pos = int(fields[1])
				if pos in pos_set and fields[2].startswith("rs"):
					records.setdefault((chrom, pos), []).append(
						(fields[2], fields[3].upper(), fields[4].upper().split(",")))
		print(f" dbSNP: chromosome {chrom} done", file=sys.stderr)
	tabix.close()
	out = []
	for c, p, a1, a2 in zip(chroms, positions, a1s, a2s):
		if c is None or p is None:
			out.append(None)
			continue
		ids = match_dbsnp(records.get((str(c), int(p)), []), a1, a2)
		out.append(",".join(ids) if ids else None)
	return out


def convert_to_rs_hg19(results, build, dbsnp_path, chain_dir):
	"""Converts the final table to rs numbers with hg19 coordinates.
	The rs mapping is done on GRCh38: GRCh37 input is lifted over to GRCh38
	first, then rs numbers are looked up in the local dbSNP VCF by position
	and alleles. Rows that already have an rs number keep it. hg19
	coordinates are obtained by liftover from GRCh38 (or taken from the
	input for GRCh37 files); the UCSC chain files for the liftover are kept
	in `chain_dir`. Both hg38 and hg19 coordinates are reported;
	the original variant ID is kept as `variant_id_input`."""
	final = results.copy()
	chroms = final["chrom"].astype(str).tolist()
	positions = final["pos"].astype(int).tolist()

	if build == "grch38":
		hg38 = list(zip(chroms, positions))
	else:
		print(f"Liftover of {len(final):,} variants GRCh37 -> GRCh38 for the rs mapping...", file=sys.stderr)
		hg38 = liftover(chroms, positions, ensure_chain(chain_dir, "grch37", "grch38"))
	final["chrom_hg38"] = [l[0] if l else None for l in hg38]
	final["pos_hg38"] = pd.array([l[1] if l else None for l in hg38], dtype="Int64")

	rsids = final["rsid"].astype(str).where(final["rsid"].astype(str).str.match(RSID_PATTERN.pattern))
	missing = rsids.isna()
	if missing.any():
		has_alleles = "effect_allele" in final.columns and "other_allele" in final.columns
		if not has_alleles:
			print("WARNING: no allele columns found -- rs numbers are only assigned "
				"where a position matches a single dbSNP record.", file=sys.stderr)
		sub = final.loc[missing]
		a1s = sub["effect_allele"].astype(str).str.upper().tolist() if has_alleles else [None] * len(sub)
		a2s = sub["other_allele"].astype(str).str.upper().tolist() if has_alleles else [None] * len(sub)
		print(f"Looking up rs numbers for {missing.sum():,} variants in dbSNP (GRCh38: {dbsnp_path})...", file=sys.stderr)
		rsids.loc[missing] = lookup_rsids_dbsnp(
			sub["chrom_hg38"].tolist(), [None if pd.isna(p) else int(p) for p in sub["pos_hg38"]],
			a1s, a2s, dbsnp_path,
		)
	final["rsid_mapped"] = rsids

	if build == "grch37":
		hg19 = list(zip(chroms, positions))
	else:
		print(f"Liftover of {len(final):,} variants GRCh38 -> GRCh37 (hg19)...", file=sys.stderr)
		hg19 = liftover(chroms, positions, ensure_chain(chain_dir, "grch38", "grch37"))
	final["chrom_hg19"] = [l[0] if l else None for l in hg19]
	final["pos_hg19"] = pd.array([l[1] if l else None for l in hg19], dtype="Int64")

	# Replace empty rs numbers with chrX:pos notation in hg19 coordinates.
	no_rsid = final["rsid_mapped"].isna() & final["pos_hg19"].notna()
	final.loc[no_rsid, "rsid_mapped"] = (
		"chr" + final.loc[no_rsid, "chrom_hg19"].astype(str) + ":" + final.loc[no_rsid, "pos_hg19"].astype(str)
	)
	if no_rsid.any():
		print(f"{no_rsid.sum():,} variants without an rs number labelled as chrN:pos (hg19).", file=sys.stderr)

	final = final.drop(columns=["chrom", "pos"]).rename(columns={"rsid": "variant_id_input", "rsid_mapped": "rsid"})
	first = ["gene", "rsid", "chrom_hg19", "pos_hg19", "pval", "chrom_hg38", "pos_hg38"]
	final = final[first + [c for c in final.columns if c not in first]]

	n = len(final)
	n_rs = final["rsid"].str.match(RSID_PATTERN.pattern, na=False).sum()
	print(f"{n_rs:,}/{n:,} variants with an rs number, "
		f"{final['pos_hg19'].notna().sum():,}/{n:,} with an hg19 position.", file=sys.stderr)
	return final.sort_values("pval", ignore_index=True)


# ---------------------------------------------------------------------
# 6. Significant SNPs
# ---------------------------------------------------------------------
def significant_snps(final, threshold):
	return final.loc[final["pval"] < threshold].reset_index(drop=True)


def print_significant(sig_naive, sig_ld, thresholds):
	cols = ["gene", "rsid", "chrom_hg19", "pos_hg19", "pval"]
	print("\n" + "=" * 70)
	if len(sig_naive):
		print(f"\n{len(sig_naive)} SNP(s) significant below the NAIVE threshold:")
		print(sig_naive[cols].to_string(index=False))
	else:
		print("\nNo SNP reaches the naive Bonferroni threshold.")

	if sig_ld is not None:
		print(f"\n--- Below the LD-CLUMPED threshold (alpha = {thresholds['ld']:.3e}) ---")
		if len(sig_ld):
			print(f"{len(sig_ld)} SNP(s) significant:")
			print(sig_ld[cols].to_string(index=False))
		else:
			print("No SNP reaches the LD-corrected threshold either.")
	else:
		print("(This says nothing yet about the LD-corrected, less strict threshold.)")


# ---------------------------------------------------------------------
# 7. Main
# ---------------------------------------------------------------------
def parse_args(argv=None):
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	source = parser.add_mutually_exclusive_group(required=True)
	source.add_argument("--sumstats", help="Path to GWAS summary-statistics file (plain, gzip or zstd compressed)")
	source.add_argument("--gwas-id", help="GWAS Catalog accession (e.g. GCST90027158): download its summary statistics into --sumstats-dir")
	parser.add_argument("--sumstats-dir", default=DEFAULT_SUMSTATS_DIR, help=f"Folder for downloaded summary statistics (default: {DEFAULT_SUMSTATS_DIR})")
	parser.add_argument("--zstd", nargs="?", type=int, const=DEFAULT_ZSTD_LEVEL, default=None, metavar="LEVEL", help=f"Re-compress the downloaded file with zstd, optionally at the given level (1-22; default level: {DEFAULT_ZSTD_LEVEL}). Off by default.")
	parser.add_argument("--keep-download", action="store_true", help="With --zstd: keep the original downloaded file next to the zstd-compressed copy")
	parser.add_argument("--outdir", required=True, help="Output folder; all intermediate and final results (pickle + CSV) go to its subfolder <outdir>/<GWAS id>/")
	parser.add_argument("--study-id", default=None, help="Name of the results subfolder. Default: the --gwas-id, or the GCST accession in the --sumstats file name (otherwise the file name without extensions)")
	parser.add_argument("--dbsnp-dir", default=DEFAULT_DBSNP_DIR, help=f"Folder for the reference files, downloaded once if missing: the dbSNP VCF (GRCh38, ~30 GB) used for the rs mapping and the UCSC liftOver chain files (default: {DEFAULT_DBSNP_DIR})")
	parser.add_argument("--dbsnp", default=None, help="Optional: use this bgzip-compressed, tabix-indexed dbSNP VCF (GRCh38) instead of the download in --dbsnp-dir. May also be an https URL (e.g. the NCBI file itself), which is then queried remotely via HTTP range requests without a bulk download.")
	parser.add_argument("--genes", default=None, help="Optional: custom comma-separated gene list (e.g. SCN1A,SCN2A). Default: the 43-gene ion channel/transporter list.")
	parser.add_argument("--ld", default=None, help="Optional: LD file (SNP_A, SNP_B, R2) for effective Bonferroni correction (manual route)")
	parser.add_argument("--ldlink-token", default=None, help="Optional: LDlink API token for automatic, live LD clumping across all genes (recommended)")
	parser.add_argument("--build", default=None, choices=["grch38", "grch37"], help="Genome build of the summary-statistics file. Use grch37 for Kunkle 2019 / Wightman 2021 (hg19); grch38 (default) for Bellenguez 2022 / the 2026 consensus. With --gwas-id the build is derived from the downloaded file where possible.")
	parser.add_argument("--margin-kb", type=int, default=MARGIN_KB, help=f"Margin around each gene in kb (default: {MARGIN_KB})")
	parser.add_argument("--reuse", action="store_true", help="Reuse existing intermediate results in --outdir instead of re-running steps. A step is only reused if its inputs (options, upstream results) are unchanged; see <step>.params.json. Downloaded files and the results of online queries (mygene.info, LDlink; stored in <outdir>/web_*.json) are always used from disk; the web is only accessed for information that is missing, so after one complete run --reuse needs no web access.")
	args = parser.parse_args(argv)
	if args.zstd is not None and not 1 <= args.zstd <= 22:
		parser.error("--zstd LEVEL must be between 1 and 22")
	if args.keep_download and args.zstd is None:
		print("WARNING: --keep-download has no effect without --zstd.", file=sys.stderr)
	return args


def study_id_from_path(path):
	"""Study name for the results subfolder: the GCST accession in the file
	name, otherwise the file name without (compression) extensions."""
	name = os.path.basename(path)
	m = re.search(r"GCST\d+", name, re.IGNORECASE)
	if m:
		return m.group(0).upper()
	return re.sub(r"(\.(tsv|txt|csv|vcf))?(\.(b?gz|zst))?$", "", name, flags=re.IGNORECASE)


def main(argv=None):
	args = parse_args(argv)
	study_id = args.study_id or (args.gwas_id.strip().upper() if args.gwas_id else study_id_from_path(args.sumstats))
	args.outdir = os.path.join(args.outdir, study_id)
	os.makedirs(args.outdir, exist_ok=True)
	print(f"Results folder: {args.outdir}", file=sys.stderr)
	gene_list = [g.strip() for g in args.genes.split(",")] if args.genes else DEFAULT_GENES

	if args.gwas_id:
		download = run_step(
			"00_sumstats_download",
			lambda: download_gwas_sumstats(args.gwas_id, args.sumstats_dir, zstd_level=args.zstd, keep_download=args.keep_download),
			args.outdir, args.reuse, to_table=lambda d: pd.DataFrame([d]),
			params={"gwas_id": args.gwas_id.strip().upper(), "zstd": args.zstd},
			valid=lambda d: os.path.exists(d["path"]),
		)
		args.sumstats = download["path"]
		if download["build"] and args.build and download["build"] != args.build:
			print(f"WARNING: --build {args.build} given, but {os.path.basename(args.sumstats)} "
				f"is {download['build']}; using {download['build']}.", file=sys.stderr)
		args.build = download["build"] or args.build
		if not download["build"] and not args.build:
			print(f"WARNING: genome build of {os.path.basename(args.sumstats)} could not be derived "
				"from its file name; assuming grch38. Check the study and pass --build if needed.", file=sys.stderr)
	args.build = args.build or "grch38"
	print(f"Summary statistics: {args.sumstats} (build: {args.build})", file=sys.stderr)

	genes = run_step(
		"01_gene_coordinates",
		lambda: fetch_gene_coordinates(gene_list, args.outdir, margin_kb=args.margin_kb, build=args.build),
		args.outdir, args.reuse, to_table=genes_to_table,
		params={"genes": gene_list, "margin_kb": args.margin_kb, "build": args.build},
	)
	results = run_step(
		"02_extracted_snps",
		lambda: extract_gene_regions(args.sumstats, genes, margin_kb=args.margin_kb),
		args.outdir, args.reuse,
		params={"sumstats": os.path.abspath(args.sumstats), "genes": step_fingerprint("01_gene_coordinates", args.outdir)},
	)
	results_fp = step_fingerprint("02_extracted_snps", args.outdir)
	summary = run_step(
		"03_per_gene_summary", lambda: summarize_per_gene(results), args.outdir, args.reuse,
		params={"results": results_fp},
	)
	print_per_gene(summary)

	thresholds = run_step(
		"04_thresholds",
		lambda: compute_thresholds(results, args.outdir, args.ld, args.ldlink_token, args.build),
		args.outdir, args.reuse, to_table=thresholds_to_table,
		params={"results": results_fp, "build": args.build, "ld": args.ld and os.path.abspath(args.ld), "ldlink": bool(args.ldlink_token)},
	)
	print_thresholds(thresholds)

	dbsnp_path = args.dbsnp or os.path.abspath(os.path.join(args.dbsnp_dir, DBSNP_URL.rsplit("/", 1)[-1]))
	final = run_step(
		"05_final_results_dbsnp_hg19",
		lambda: convert_to_rs_hg19(results, args.build, args.dbsnp or ensure_dbsnp(args.dbsnp_dir), args.dbsnp_dir),
		args.outdir, args.reuse,
		params={"results": results_fp, "build": args.build, "dbsnp": dbsnp_path, "liftover": "ucsc_chain"},
		legacy_ok=False,
	)
	# Cheap filters of step 05: always recomputed, so they never lag behind it.
	sig_naive = run_step("06_significant_naive", lambda: significant_snps(final, thresholds["naive"]), args.outdir)
	sig_ld = None
	if thresholds["ld"] is not None:
		sig_ld = run_step("07_significant_ld", lambda: significant_snps(final, thresholds["ld"]), args.outdir)
	print_significant(sig_naive, sig_ld, thresholds)


if __name__ == "__main__":
	main()


# ---------------------------------------------------------------------
# APPENDIX: how to obtain an LD file for option (b)?
# ---------------------------------------------------------------------
# Option 1 (PLINK + 1000 Genomes EUR reference, local):
#   plink2 --pfile 1000G_EUR_GRCh38 \
#     --chr 2 --from-bp 165964641 --to-bp 166169161 \
#     --r2-unphased --ld-window-r2 0 \
#     --out scn1a_ld
#   (repeat for SLC9A1 on chr1, and merge the two .vcor files into
#   a single file with columns SNP_A, SNP_B, R2)
#
# Option 2 (LDlink API, no local reference data needed):
#   https://ldlink.nih.gov/?tab=ldmatrix
#   -> enter the rsIDs of your top SNPs per gene, choose the EUR population,
#   export the r2 matrix, and convert it to the SNP_A/SNP_B/R2
#   format this script expects.
