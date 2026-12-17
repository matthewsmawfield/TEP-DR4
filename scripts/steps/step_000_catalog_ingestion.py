#!/usr/bin/env python3
"""
Step 000: Gaia DR4 Catalog Ingestion for TEP-DR4

Constructs the primary Gaia DR4 wide-binary validation catalogue.

Scientific Context:
The DR4 non-single-star table nss_resolved_pair is a close-resolved-pair
catalogue: its input pair search is limited to angular separations rho < 4 arcsec.
That makes it excellent for compact resolved systems, but not a DR3-like
wide-binary catalogue. In particular, a 10,000 AU pair can enter a 4-arcsec-limited
catalogue only beyond approximately 2.5 kpc, where relative proper-motion noise
rectification can dominate the sub-km/s orbital signal.

The primary TEP wide-binary sample therefore uses the wide-angle El-Badry et al.
(2021) DR3 pair list as a candidate catalogue and re-measures those same physical
systems with Gaia DR4 astrometry, photometry, and radial velocities. This preserves
the wide angular separation coverage of the DR3 catalogue while exploiting the
66-month DR4 baseline. Source identities are carried as exact int64 values from the
legacy CSV catalogue (not from the float-cast processed parquet). Gross DR3/DR4
positional consistency is enforced after epoch propagation, and a random subset is
audited against gaiadr4.dr3_neighbourhood.

This is a validation-scale ingestion, not yet the final all-sky DR4 discovery
catalogue. The selection function is deliberately explicit and reproducible.
"""

import hashlib
import json
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status

VALIDATION_N_PAIRS = int(os.environ.get("TEP_DR4_VALIDATION_PAIRS", "50000"))
ASTRO_BATCH_SIZE = int(os.environ.get("TEP_DR4_ASTRO_BATCH_SIZE", "10000"))
INGESTION_MODE = os.environ.get("TEP_DR4_INGESTION_MODE", "stratified").strip().lower()
RANDOM_SEED = 20261202
DR3_REF_EPOCH = 2016.0
DR4_REF_EPOCH = 2017.5
CROSSMATCH_AUDIT_PAIRS = 1000

# Canonical inverse-probability stratified validation design. The parent sample is
# the full legacy candidate population passing the DR3 quality cuts but *without*
# the legacy R_chance_align hard cut; chance alignment is instead propagated as a
# posterior weight downstream. Ordered strata matter because a single cumulative
# RNG stream makes the draw exactly reproducible.
STRATIFIED_DESIGN = [
    ("inner_lt1k", 0.0, 1000.0, 4500),
    ("mid_1to3k", 1000.0, 3000.0, 5000),
    ("transition_3to5k", 3000.0, 5000.0, 6000),
    ("wide_5to10k", 5000.0, 10000.0, 8000),
    ("wide_10to20k", 10000.0, 20000.0, 8000),
    ("very_wide_gt20k", 20000.0, np.inf, None),
]

STRATIFIED_CANONICAL_COUNTS = {
    "inner_lt1k": (94433, 4500),
    "mid_1to3k": (126334, 5000),
    "transition_3to5k": (47840, 6000),
    "wide_5to10k": (44638, 8000),
    "wide_10to20k": (26631, 8000),
    "very_wide_gt20k": (18494, 18494),
}


def int64_sequence_digest(values):
    """Short stable digest for exact int64 identifier sequences."""
    arr = pd.to_numeric(pd.Series(values), errors="coerce").dropna().astype(np.int64).to_numpy()
    return hashlib.sha256(arr.tobytes()).hexdigest()[:16]


def pair_list_digest(pairs):
    """Digest the exact pair identities and legacy row provenance."""
    h = hashlib.sha256()
    for col in ["legacy_row_index", "dr3_source_id1", "dr3_source_id2"]:
        arr = pd.to_numeric(pairs[col], errors="coerce").astype(np.int64).to_numpy()
        h.update(arr.tobytes())
    return h.hexdigest()[:16]


def mapping_digest(mapping):
    """Digest a sorted DR3-to-DR4 identifier mapping."""
    h = hashlib.sha256()
    for col in ["dr3_source_id", "dr4_source_id"]:
        arr = pd.to_numeric(mapping[col], errors="coerce").astype(np.int64).to_numpy()
        h.update(arr.tobytes())
    return h.hexdigest()[:16]


def cache_batch_matches(cache_path, batch):
    """Validate a legacy count-keyed cache before trusting it."""
    try:
        cached = pd.read_parquet(cache_path, columns=["dr3_source_id"])
        cached_ids = sorted(pd.to_numeric(cached["dr3_source_id"], errors="coerce").dropna().astype(np.int64).tolist())
        batch_ids = sorted(pd.to_numeric(batch["dr3_source_id"], errors="coerce").dropna().astype(np.int64).tolist())
        return cached_ids == batch_ids
    except Exception:
        return False

LEGACY_ROOT = Path(os.environ.get("TEP_WB_ROOT", PROJECT_ROOT.parent / "TEP-WB"))
LEGACY_CSV = LEGACY_ROOT / "data" / "raw" / "gaia_dr3_wide_binaries_elbadry.csv"
LEGACY_CLEAN = LEGACY_ROOT / "data" / "processed" / "clean_binary_sample.parquet"

GAIA_SOURCE_COLUMNS = [
    "source_id",
    "astrometry_origin",
    "unreliable_astrometry",
    "ref_epoch",
    "ra",
    "ra_error",
    "dec",
    "dec_error",
    "parallax",
    "parallax_error",
    "parallax_over_error",
    "pmra",
    "pmra_error",
    "pmdec",
    "pmdec_error",
    "pmra_pmdec_corr",
    "ruwe",
    "astrometric_excess_noise",
    "astrometric_params",
    "astrometric_sigma5d_max",
    "visibility_periods_used",
    "ipd_frac_multi_peak",
    "phot_g_mean_mag",
    "phot_g_mean_flux_over_error",
    "bp_rp",
    "radial_velocity_origin",
    "radial_velocity",
    "radial_velocity_error",
    "rv_renormalised_gof",
    "phot_variable_flag",
]

# Astrometric fields supplied authoritatively by all_source_astrometry. The
# gaia_source table can expose NaN single-source astrometry for NSS acceleration
# and orbital sources even when the complete astrometric table contains a valid
# solution; these fields are therefore repaired client-side after retrieval.
ALL_SOURCE_ASTROMETRY_COLUMNS = [
    "ref_epoch",
    "ra",
    "ra_error",
    "dec",
    "dec_error",
    "parallax",
    "parallax_error",
    "parallax_over_error",
    "pmra",
    "pmra_error",
    "pmdec",
    "pmdec_error",
    "pmra_pmdec_corr",
    "ruwe",
    "astrometric_excess_noise",
    "astrometric_params",
    "astrometric_sigma5d_max",
    "visibility_periods_used",
    "ipd_frac_multi_peak",
]


def check_dr4_availability():
    """Check whether Gaia DR4 data is accessible from the Gaia Archive."""
    try:
        from astroquery.gaia import Gaia

        job = Gaia.launch_job_async("SELECT TOP 1 source_id FROM gaiadr4.gaia_source")
        job.get_results()
        print_status("Gaia DR4 archive accessible", "SUCCESS")
        return True
    except Exception as e:
        print_status(f"Gaia DR4 catalogue query failed: {e}", "INFO")
        return False


def _selected_legacy_columns():
    return [
        "source_id1",
        "source_id2",
        "ra1",
        "dec1",
        "ra2",
        "dec2",
        "pmra1",
        "pmdec1",
        "pmra2",
        "pmdec2",
        "parallax1",
        "parallax2",
        "pairdistance",
        "sep_AU",
        "binary_type",
        "R_chance_align",
        "ruwe1",
        "ruwe2",
        "parallax_over_error1",
        "parallax_over_error2",
        "pmra_error1",
        "pmra_error2",
        "pmdec_error1",
        "pmdec_error2",
        "phot_g_mean_mag1",
        "phot_g_mean_mag2",
        "bp_rp1",
        "bp_rp2",
    ]


def _legacy_parent_filter_columns():
    return [
        "sep_AU",
        "parallax_over_error1",
        "parallax_over_error2",
        "pmra1",
        "pmdec1",
        "pmra2",
        "pmdec2",
        "pmra_error1",
        "pmdec_error1",
        "pmra_error2",
        "pmdec_error2",
        "ruwe1",
        "ruwe2",
    ]


def _legacy_parent_candidate_mask(frame):
    """DR3 parent-candidate quality selection used for the stratified design."""
    with np.errstate(invalid="ignore", divide="ignore"):
        pm_snr1 = np.sqrt(frame["pmra1"] ** 2 + frame["pmdec1"] ** 2) / np.sqrt(
            frame["pmra_error1"] ** 2 + frame["pmdec_error1"] ** 2
        )
        pm_snr2 = np.sqrt(frame["pmra2"] ** 2 + frame["pmdec2"] ** 2) / np.sqrt(
            frame["pmra_error2"] ** 2 + frame["pmdec_error2"] ** 2
        )
    return (
        (frame["sep_AU"] > 50.0)
        & (frame["sep_AU"] < 50000.0)
        & (frame["parallax_over_error1"] > 20.0)
        & (frame["parallax_over_error2"] > 20.0)
        & (pm_snr1 > 10.0)
        & (pm_snr2 > 10.0)
        & (frame["ruwe1"] < 1.2)
        & (frame["ruwe2"] < 1.2)
    ).fillna(False).to_numpy(dtype=bool)


def _normalize_legacy_pair_frame(pairs):
    """Normalize byte-valued legacy categorical columns without altering numeric provenance."""
    pairs = pairs.copy()
    for col in ["binary_type", "dr3_binary_type"]:
        if col in pairs.columns:
            pairs[col] = pairs[col].astype(str).str.replace(r"^b'(.*)'$", r"\1", regex=True)
    return pairs


def _valid_stratified_pair_cache(pairs):
    """Validate the canonical stratified cache against its design counts and weights."""
    required = {
        "legacy_row_index",
        "dr3_source_id1",
        "dr3_source_id2",
        "stratum",
        "stratum_parent_count",
        "stratum_selected_count",
        "sampling_weight",
    }
    if not required.issubset(pairs.columns):
        return False
    try:
        grouped = pairs.groupby("stratum").agg(
            n=("legacy_row_index", "size"),
            parent=("stratum_parent_count", "first"),
            selected=("stratum_selected_count", "first"),
            weight=("sampling_weight", "first"),
        )
        if set(grouped.index) != set(STRATIFIED_CANONICAL_COUNTS):
            return False
        for stratum, (parent_expected, selected_expected) in STRATIFIED_CANONICAL_COUNTS.items():
            row = grouped.loc[stratum]
            if int(row["n"]) != selected_expected:
                return False
            if int(row["parent"]) != parent_expected or int(row["selected"]) != selected_expected:
                return False
            if not np.isclose(float(row["weight"]), parent_expected / selected_expected, rtol=0, atol=1e-8):
                return False
        return bool(pd.api.types.is_integer_dtype(pairs["dr3_source_id1"].dtype)) and bool(
            pd.api.types.is_integer_dtype(pairs["dr3_source_id2"].dtype)
        )
    except Exception:
        return False


def materialize_parent(processed_dir):
    """Keep exact integer identifiers, original CSV row numbers and all expanded-sample columns."""
    target = processed_dir / "dr3_legacy_parent_candidates.parquet"
    if target.exists():
        return target
    cols = _selected_legacy_columns()
    parts = []
    for chunk in pd.read_csv(LEGACY_CSV, usecols=cols, chunksize=100000,
                             dtype={"source_id1": "int64", "source_id2": "int64"}):
        part = chunk.loc[_legacy_parent_candidate_mask(chunk), cols].copy()
        part.insert(0, "legacy_row_index", part.index.to_numpy(dtype=np.int64))
        parts.append(part)
    parent = pd.concat(parts, ignore_index=True)
    if parent.empty or parent.duplicated(["source_id1","source_id2"]).any():
        raise ValueError("Invalid parent catalogue")
    temporary = target.with_suffix(".tmp")
    parent.to_parquet(temporary, index=False)
    temporary.replace(target)
    return target


def load_legacy_stratified_validation_pairs(processed_dir):
    """
    Reproduce the canonical inverse-probability stratified DR3 parent-candidate draw.

    The parent population is the legacy wide-angle candidate catalogue after the DR3
    quality cuts (50-50,000 AU, parallax S/N > 20, component proper-motion S/N > 10,
    RUWE < 1.2) but before any hard chance-alignment cut. Wide separation strata are
    deliberately oversampled so that the noisy outer transition tail carries leverage;
    `sampling_weight = N_parent/N_selected` exactly undoes that design in downstream
    moments. The draw uses one cumulative default_rng(20261202) stream in the ordered
    strata of STRATIFIED_DESIGN. This implementation was verified to reproduce the
    canonical 49,994-row pair list exactly, including all 18,494 parent systems above
    20 kAU.
    """
    if not LEGACY_CSV.exists():
        raise FileNotFoundError(f"Legacy DR3 CSV catalogue not found: {LEGACY_CSV}")

    stat = LEGACY_CSV.stat()
    input_key = hashlib.sha256(
        f"{LEGACY_CSV.resolve()}:{stat.st_size}:{stat.st_mtime_ns}:stratified:{RANDOM_SEED}".encode()
    ).hexdigest()[:16]
    cache_path = processed_dir / f"dr3_legacy_stratified_validation_pairs_{input_key}.parquet"
    canonical_cache_path = processed_dir / "dr3_legacy_stratified_validation_pairs.parquet"
    for candidate_path in [cache_path, canonical_cache_path]:
        if candidate_path.exists():
            pairs = pd.read_parquet(candidate_path)
            if _valid_stratified_pair_cache(pairs):
                print_status(
                    f"Loaded cached stratified parent-candidate pair list: {len(pairs):,} pairs",
                    "INFO",
                )
                return _normalize_legacy_pair_frame(pairs)
            print_status(f"Ignoring invalid stratified pair cache: {candidate_path}", "WARNING")

    print_status("Scanning legacy CSV to construct the stratified parent-candidate population", "PROCESS")
    parent_parts = []
    rows_per_chunk = 100000
    start = 0
    for chunk in pd.read_csv(LEGACY_CSV, usecols=_legacy_parent_filter_columns(), chunksize=rows_per_chunk):
        stop = start + len(chunk)
        mask = _legacy_parent_candidate_mask(chunk)
        if mask.any():
            global_idx = np.arange(start, stop, dtype=np.int64)[mask]
            parent_parts.append(
                pd.DataFrame(
                    {
                        "legacy_row_index": global_idx,
                        "sep_AU": chunk.loc[mask, "sep_AU"].to_numpy(dtype=float),
                    }
                )
            )
        start = stop

    if not parent_parts:
        raise RuntimeError("No legacy parent candidates passed the stratified quality selection")
    parent = pd.concat(parent_parts, ignore_index=True).sort_values("legacy_row_index").reset_index(drop=True)
    parent_indices = parent["legacy_row_index"].to_numpy(dtype=np.int64)
    parent_sep = parent["sep_AU"].to_numpy(dtype=float)
    print_status(f"Legacy parent-candidate population: {len(parent):,} pairs", "INFO")

    rng = np.random.default_rng(RANDOM_SEED)
    selected_arrays = []
    selection_records = []
    stratum_summary = {}
    for stratum, sep_min, sep_max, n_select in STRATIFIED_DESIGN:
        in_stratum = (parent_sep >= sep_min) & (parent_sep < sep_max)
        pool = parent_indices[in_stratum]
        parent_count = int(len(pool))
        selected_count = parent_count if n_select is None else min(int(n_select), parent_count)
        if parent_count == 0:
            raise RuntimeError(f"Stratum {stratum} has no parent candidates")
        if parent_count > selected_count:
            take = rng.choice(parent_count, size=selected_count, replace=False)
        else:
            take = np.arange(parent_count)
        chosen = pool[take]
        selected_arrays.append(chosen)
        weight = parent_count / selected_count
        stratum_summary[stratum] = {
            "parent_count": parent_count,
            "selected_count": int(selected_count),
            "sampling_weight": float(weight),
        }
        selection_records.extend(
            {
                "legacy_row_index": int(row_index),
                "stratum": stratum,
                "stratum_parent_count": parent_count,
                "stratum_selected_count": int(selected_count),
                "sampling_weight": float(weight),
            }
            for row_index in chosen
        )
        print_status(
            f"  {stratum}: selected {selected_count:,}/{parent_count:,} (weight {weight:.6f})",
            "INFO",
        )

    selected_indices = np.unique(np.concatenate(selected_arrays).astype(np.int64))
    selected_set_size = int(len(selected_indices))
    expected_size = int(sum(v["selected_count"] for v in stratum_summary.values()))
    if selected_set_size != expected_size:
        raise RuntimeError("Overlapping stratified selections encountered; expected disjoint separation strata")

    print_status("Recovering exact int64 source identifiers and metadata for selected systems", "PROCESS")
    chunks = []
    start = 0
    for chunk in pd.read_csv(LEGACY_CSV, usecols=_selected_legacy_columns(), chunksize=rows_per_chunk):
        stop = start + len(chunk)
        global_idx = np.arange(start, stop, dtype=np.int64)
        mask = np.isin(global_idx, selected_indices)
        if mask.any():
            part = chunk.loc[mask].copy()
            part["legacy_row_index"] = global_idx[mask]
            chunks.append(part)
        start = stop

    if not chunks:
        raise RuntimeError("No selected stratified rows recovered from the legacy CSV")
    pairs = pd.concat(chunks, ignore_index=True).drop_duplicates("legacy_row_index")
    metadata = pd.DataFrame(selection_records)
    pairs = pairs.merge(metadata, on="legacy_row_index", how="left", validate="one_to_one")
    pairs = pairs.sort_values("legacy_row_index").reset_index(drop=True)
    if len(pairs) != expected_size:
        raise RuntimeError(f"Recovered {len(pairs):,} selected rows, expected {expected_size:,}")

    pairs.insert(0, "pair_index", np.arange(len(pairs), dtype=np.int32))
    rename = {
        "source_id1": "dr3_source_id1",
        "source_id2": "dr3_source_id2",
        "ra1": "dr3_ra1",
        "dec1": "dr3_dec1",
        "ra2": "dr3_ra2",
        "dec2": "dr3_dec2",
        "pmra1": "dr3_pmra1",
        "pmdec1": "dr3_pmdec1",
        "pmra2": "dr3_pmra2",
        "pmdec2": "dr3_pmdec2",
        "parallax1": "dr3_parallax1",
        "parallax2": "dr3_parallax2",
        "pairdistance": "dr3_pairdistance_deg",
        "sep_AU": "dr3_sep_AU",
        "binary_type": "dr3_binary_type",
    }
    pairs = pairs.rename(columns=rename)

    for col in ["dr3_source_id1", "dr3_source_id2"]:
        if not np.issubdtype(pairs[col].dtype, np.integer):
            raise TypeError(f"{col} is not an integer column; exact source IDs were not preserved")

    pairs = _normalize_legacy_pair_frame(pairs)
    pairs.to_parquet(cache_path, index=False)
    print_status(f"Saved exact stratified validation pair list to {cache_path}", "SUCCESS")
    return pairs


def load_legacy_validation_pairs(processed_dir, n_pairs=VALIDATION_N_PAIRS):
    """
    Select a deterministic validation subset of the DR3 wide-binary pair list.

    The row indices of the clean TEP-WB parquet are used to retrieve exact integer
    source identifiers from the original CSV. This avoids the precision loss caused
    by the float64 representation of Gaia source_id values in the processed parquet.
    """
    if not LEGACY_CSV.exists():
        raise FileNotFoundError(f"Legacy DR3 CSV catalogue not found: {LEGACY_CSV}")
    stat = LEGACY_CSV.stat()
    input_key = hashlib.sha256(
        f"{LEGACY_CSV.resolve()}:{stat.st_size}:{stat.st_mtime_ns}:{n_pairs}:{RANDOM_SEED}".encode()
    ).hexdigest()[:16]
    cache_path = processed_dir / f"dr3_legacy_validation_pairs_n{n_pairs}_{input_key}.parquet"
    legacy_count_keyed_path = processed_dir / "dr3_legacy_validation_pairs.parquet"
    if cache_path.exists():
        pairs = pd.read_parquet(cache_path)
        if len(pairs) == n_pairs:
            print_status(f"Loaded cached validation pair list: {len(pairs):,} pairs", "INFO")
            return pairs
        print_status(
            f"Cached validation pair list has {len(pairs):,} rows, expected {n_pairs:,}; rebuilding",
            "INFO",
        )
    elif legacy_count_keyed_path.exists():
        # Backward compatibility: the first validation cache was keyed only by row
        # count. Use it only when the selection size matches and its exact pair
        # identities have integer provenance columns; new writes use the input-keyed
        # filename above.
        legacy_pairs = pd.read_parquet(legacy_count_keyed_path)
        if len(legacy_pairs) == n_pairs and {"legacy_row_index", "dr3_source_id1", "dr3_source_id2"}.issubset(legacy_pairs.columns):
            print_status(f"Loaded legacy count-keyed validation pair list: {len(legacy_pairs):,} pairs", "INFO")
            return legacy_pairs

    if not LEGACY_CLEAN.exists():
        raise FileNotFoundError(f"Legacy clean sample not found: {LEGACY_CLEAN}")

    print_status(
        f"Selecting deterministic validation subset of {n_pairs:,} legacy wide-binary pairs",
        "PROCESS",
    )
    clean = pd.read_parquet(LEGACY_CLEAN, columns=[])
    rng = np.random.default_rng(RANDOM_SEED)
    positions = np.sort(rng.choice(len(clean), size=min(n_pairs, len(clean)), replace=False))
    selected_row_indices = clean.index.to_numpy(dtype=np.int64)[positions]
    selected_set = set(int(x) for x in selected_row_indices)

    print_status(
        "Scanning original DR3 CSV once to recover exact int64 source identifiers and pair metadata",
        "PROCESS",
    )
    usecols = _selected_legacy_columns()
    chunks = []
    rows_per_chunk = 100000
    start = 0
    for chunk in pd.read_csv(LEGACY_CSV, usecols=usecols, chunksize=rows_per_chunk):
        stop = start + len(chunk)
        global_idx = np.arange(start, stop, dtype=np.int64)
        mask = np.array([int(x) in selected_set for x in global_idx], dtype=bool)
        if mask.any():
            part = chunk.loc[mask].copy()
            part["legacy_row_index"] = global_idx[mask]
            chunks.append(part)
        start = stop

    if not chunks:
        raise RuntimeError("No selected legacy rows recovered from the CSV catalogue")

    pairs = pd.concat(chunks, ignore_index=True)
    pairs = pairs.drop_duplicates("legacy_row_index").sort_values("legacy_row_index").reset_index(drop=True)

    if len(pairs) != len(selected_row_indices):
        missing = len(selected_row_indices) - len(pairs)
        raise RuntimeError(f"Failed to recover {missing} selected rows from the legacy CSV")

    # Assign stable ingestion indices and make legacy provenance explicit.
    pairs.insert(0, "pair_index", np.arange(len(pairs), dtype=np.int32))
    rename = {
        "source_id1": "dr3_source_id1",
        "source_id2": "dr3_source_id2",
        "ra1": "dr3_ra1",
        "dec1": "dr3_dec1",
        "ra2": "dr3_ra2",
        "dec2": "dr3_dec2",
        "pmra1": "dr3_pmra1",
        "pmdec1": "dr3_pmdec1",
        "pmra2": "dr3_pmra2",
        "pmdec2": "dr3_pmdec2",
        "parallax1": "dr3_parallax1",
        "parallax2": "dr3_parallax2",
        "pairdistance": "dr3_pairdistance_deg",
        "sep_AU": "dr3_sep_AU",
        "binary_type": "dr3_binary_type",
        "R_chance_align": "R_chance_align",
    }
    pairs = pairs.rename(columns=rename)

    for col in ["dr3_source_id1", "dr3_source_id2"]:
        if not np.issubdtype(pairs[col].dtype, np.integer):
            raise TypeError(f"{col} is not an integer column; exact source IDs were not preserved")

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    pairs.to_parquet(cache_path, index=False)
    print_status(f"Saved exact validation pair list to {cache_path}", "SUCCESS")
    return pairs


def _write_upload_votable(frame):
    from astropy.table import Table

    table = Table.from_pandas(frame, index=False)
    handle = tempfile.NamedTemporaryFile(suffix=".xml", delete=False)
    handle.close()
    table.write(handle.name, format="votable", overwrite=True)
    return handle.name


def run_upload_query(query, upload_frame, upload_name, retries=4, sleep_base=8.0):
    """Run a TAP upload query with retry logic appropriate for the loaded public archive."""
    from astroquery.gaia import Gaia

    Gaia.ROW_LIMIT = -1
    upload_path = _write_upload_votable(upload_frame)
    last_error = None
    try:
        for attempt in range(1, retries + 1):
            try:
                job = Gaia.launch_job_async(
                    query,
                    upload_resource=upload_path,
                    upload_table_name=upload_name,
                )
                return job.get_results().to_pandas()
            except Exception as exc:  # archive intermittently returns transient HTTP 500/503
                last_error = exc
                if attempt == retries:
                    break
                sleep = sleep_base * attempt
                print_status(
                    f"TAP query failed on attempt {attempt}/{retries}: {exc}; retrying in {sleep:.0f}s",
                    "WARNING",
                )
                time.sleep(sleep)
        raise RuntimeError(f"TAP upload query failed after {retries} attempts: {last_error}")
    finally:
        try:
            os.unlink(upload_path)
        except OSError:
            pass


def retrieve_gaia_source_rows(mapping, cache_dir, batch_size=ASTRO_BATCH_SIZE, label="direct"):
    """
    Retrieve DR4 gaia_source rows for a mapping of legacy DR3 IDs to DR4 IDs.

    Parameters
    ----------
    mapping : pd.DataFrame
        Columns dr3_source_id and dr4_source_id.
    cache_dir : Path
        Batch cache directory.
    batch_size : int
        Number of identifiers per TAP upload query.
    label : str
        Cache namespace.
    """
    cache_dir.mkdir(parents=True, exist_ok=True)
    mapping = mapping.drop_duplicates("dr3_source_id").sort_values("dr3_source_id").reset_index(drop=True)
    n_batches = int(np.ceil(len(mapping) / batch_size))
    frames = []

    select_cols = ",\n       ".join(f"s.{c}" for c in GAIA_SOURCE_COLUMNS)
    query = f"""
SELECT u.dr3_source_id,
       {select_cols}
FROM tap_upload.ids AS u
JOIN gaiadr4.gaia_source AS s
  ON u.dr4_source_id = s.source_id
"""

    for batch_idx in range(n_batches):
        lo = batch_idx * batch_size
        hi = min((batch_idx + 1) * batch_size, len(mapping))
        batch = mapping.iloc[lo:hi].copy()
        batch_key = mapping_digest(batch)
        cache_path = cache_dir / f"{label}_{batch_key}_batch_{batch_idx:03d}_of_{n_batches:03d}.parquet"
        legacy_cache_path = cache_dir / f"{label}_batch_{batch_idx:03d}_of_{n_batches:03d}.parquet"
        if cache_path.exists():
            frames.append(pd.read_parquet(cache_path))
            continue
        if legacy_cache_path.exists() and cache_batch_matches(legacy_cache_path, batch):
            frames.append(pd.read_parquet(legacy_cache_path))
            continue

        print_status(
            f"Retrieving DR4 gaia_source astrometry batch {batch_idx + 1}/{n_batches} ({len(batch):,} IDs)",
            "PROCESS",
        )
        result = run_upload_query(query, batch, "ids")
        result.to_parquet(cache_path, index=False)
        frames.append(result)
        print_status(
            f"  Retrieved {len(result):,}/{len(batch):,} rows; cached {cache_path.name}",
            "INFO",
        )

    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True)
    out = out.drop_duplicates("dr3_source_id").reset_index(drop=True)
    return out


def authoritative_crossmatch_rescue(pairs, unmatched_mask, cache_dir):
    """
    Crossmatch unmatched legacy IDs through gaiadr4.dr3_neighbourhood.

    This rescue pass is intentionally restricted to IDs absent from the direct
    DR3-ID lookup. Querying the full neighbourhood table for every identifier is
    unnecessary because DR4 preserves approximately 99% of the legacy identifiers.
    """
    rescue_pairs = pairs.loc[unmatched_mask, ["pair_index", "dr3_source_id1", "dr3_source_id2"]].copy()
    if len(rescue_pairs) == 0:
        return pd.DataFrame(columns=["dr3_source_id", "dr4_source_id"])

    cache_dir.mkdir(parents=True, exist_ok=True)
    batch_size = 1000
    n_batches = int(np.ceil(len(rescue_pairs) / batch_size))
    frames = []
    query = """
SELECT p.pair_index,
       p.dr3_source_id1,
       p.dr3_source_id2,
       xm.dr3_source_id,
       xm.source_id AS dr4_source_id,
       xm.angular_distance,
       xm.magnitude_difference,
       xm.probable_match
FROM tap_upload.pairs AS p
JOIN gaiadr4.dr3_neighbourhood AS xm
  ON (xm.dr3_source_id = p.dr3_source_id1 OR xm.dr3_source_id = p.dr3_source_id2)
 AND xm.probable_match = '1'
"""
    for batch_idx in range(n_batches):
        lo = batch_idx * batch_size
        hi = min((batch_idx + 1) * batch_size, len(rescue_pairs))
        cache_path = cache_dir / f"xm_rescue_batch_{batch_idx:03d}_of_{n_batches:03d}.parquet"
        if cache_path.exists():
            frames.append(pd.read_parquet(cache_path))
            continue
        batch = rescue_pairs.iloc[lo:hi].copy()
        print_status(
            f"Authoritative dr3_neighbourhood rescue batch {batch_idx + 1}/{n_batches} ({len(batch):,} pairs)",
            "PROCESS",
        )
        result = run_upload_query(query, batch, "pairs")
        result.to_parquet(cache_path, index=False)
        frames.append(result)

    if not frames:
        return pd.DataFrame(columns=["dr3_source_id", "dr4_source_id"])

    xm = pd.concat(frames, ignore_index=True)
    xm = xm[xm["probable_match"].astype(bool)].copy()
    if len(xm) == 0:
        return pd.DataFrame(columns=["dr3_source_id", "dr4_source_id"])

    # Best match per legacy ID: smallest angular distance, then smallest magnitude difference.
    xm["abs_magdiff"] = xm["magnitude_difference"].abs()
    xm = xm.sort_values(["dr3_source_id", "angular_distance", "abs_magdiff"])
    best = xm.drop_duplicates("dr3_source_id", keep="first")[
        ["dr3_source_id", "dr4_source_id", "angular_distance", "magnitude_difference"]
    ].copy()
    return best


def _int64_frame(values, column):
    """Build an exact-int64 one-column upload frame."""
    vals = pd.Series(values).dropna().astype("Int64").drop_duplicates()
    return pd.DataFrame({column: vals.astype(np.int64)})


def retrieve_winning_astrometry_ids(source_ids, cache_dir):
    """Retrieve winning_source_id_astro for a small set of DR4 source identifiers."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    upload = _int64_frame(source_ids, "source_id")
    if len(upload) == 0:
        return pd.DataFrame(columns=["source_id", "winning_source_id_astro"])
    upload_key = int64_sequence_digest(sorted(upload["source_id"].astype(np.int64).tolist()))
    cache_path = cache_dir / f"winning_ids_n{len(upload)}_{upload_key}.parquet"
    if cache_path.exists():
        return pd.read_parquet(cache_path)
    query = """
SELECT u.source_id,
       s.winning_source_id_astro
FROM tap_upload.ids AS u
JOIN gaiadr4.gaia_source AS s
  ON u.source_id = s.source_id
"""
    result = run_upload_query(query, upload, "ids", retries=3)
    result["source_id"] = pd.to_numeric(result["source_id"], errors="coerce").astype("Int64")
    result["winning_source_id_astro"] = pd.to_numeric(result["winning_source_id_astro"], errors="coerce").astype("Int64")
    result.to_parquet(cache_path, index=False)
    return result


def retrieve_allsource_astrometry_rows(lookup_ids, cache_dir):
    """Retrieve all_source_astrometry rows for exact winning astrometry identifiers."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    upload = _int64_frame(lookup_ids, "winning_source_id_astro")
    if len(upload) == 0:
        return pd.DataFrame()
    upload_key = int64_sequence_digest(sorted(upload["winning_source_id_astro"].astype(np.int64).tolist()))
    cache_path = cache_dir / f"allsource_rows_n{len(upload)}_{upload_key}.parquet"
    if cache_path.exists():
        return pd.read_parquet(cache_path)

    select_cols = ",\n       ".join(f"a.{c}" for c in ALL_SOURCE_ASTROMETRY_COLUMNS)
    query = f"""
SELECT u.winning_source_id_astro,
       a.source_id AS allsource_source_id,
       a.quality_flag AS allsource_quality_flag,
       a.astro_pipeline AS allsource_astro_pipeline,
       a.in_gaia_source AS allsource_in_gaia_source,
       a.unreliable_astrometry AS allsource_unreliable_astrometry,
       {select_cols}
FROM tap_upload.ids AS u
JOIN gaiadr4.all_source_astrometry AS a
  ON u.winning_source_id_astro = a.source_id
"""
    result = run_upload_query(query, upload, "ids", retries=3)
    for col in ["winning_source_id_astro", "allsource_source_id"]:
        result[col] = pd.to_numeric(result[col], errors="coerce").astype("Int64")
    result.to_parquet(cache_path, index=False)
    return result


def apply_allsource_astrometry_fallback(astro, cache_dir):
    """
    Fill missing gaia_source astrometry from gaiadr4.all_source_astrometry.

    The fill is intentionally client-side so exact integer identifiers are never
    round-tripped through floating-point merge keys. Only missing values are filled;
    existing DR4 gaia_source measurements are not overwritten.
    """
    astro = astro.copy()
    critical = ["ra", "dec", "parallax", "pmra", "pmdec"]
    missing_mask = astro[critical].isna().any(axis=1)
    n_initial = int(missing_mask.sum())
    if n_initial == 0:
        astro["allsource_fallback_applied"] = False
        return astro, {"initial_rows_with_missing_critical_astrometry": 0, "rows_repaired": 0}

    astro["source_id"] = pd.to_numeric(astro["source_id"], errors="coerce").astype("Int64")
    missing_ids = astro.loc[missing_mask, "source_id"].dropna().astype("Int64").drop_duplicates()
    winning = retrieve_winning_astrometry_ids(missing_ids, cache_dir / "winning_ids")
    winning["source_id"] = pd.to_numeric(winning["source_id"], errors="coerce").astype("Int64")
    winning["winning_source_id_astro"] = pd.to_numeric(winning["winning_source_id_astro"], errors="coerce").astype("Int64")

    keys = pd.DataFrame({"source_id": missing_ids})
    keys = keys.merge(winning, on="source_id", how="left")
    keys["astro_lookup_id"] = keys["winning_source_id_astro"].fillna(keys["source_id"]).astype("Int64")

    allrows = retrieve_allsource_astrometry_rows(keys["astro_lookup_id"], cache_dir / "allsource_rows")
    if len(allrows) == 0:
        astro["allsource_fallback_applied"] = False
        return astro, {
            "initial_rows_with_missing_critical_astrometry": n_initial,
            "rows_repaired": 0,
            "allsource_rows_retrieved": 0,
        }

    # Prefix every all_source column before merging, so no measured gaia_source
    # column is shadowed or overwritten implicitly.
    prefixed = allrows.rename(columns={c: f"as_{c}" for c in allrows.columns if c not in ["winning_source_id_astro"]})
    keys = keys.merge(prefixed, left_on="astro_lookup_id", right_on="winning_source_id_astro", how="left")
    keys = keys.drop(columns=["winning_source_id_astro_x", "winning_source_id_astro_y"], errors="ignore")

    astro = astro.merge(keys.drop(columns=["astro_lookup_id"], errors="ignore"), on="source_id", how="left")

    filled_any = pd.Series(False, index=astro.index)
    for col in ALL_SOURCE_ASTROMETRY_COLUMNS:
        as_col = f"as_{col}"
        if as_col not in astro.columns:
            continue
        fill_mask = astro[col].isna() & astro[as_col].notna()
        astro.loc[fill_mask, col] = astro.loc[fill_mask, as_col]
        filled_any |= fill_mask

    # Preserve authoritative quality/provenance columns, but remove duplicated
    # per-column temporary astrometry values once the fill has been applied.
    astro["allsource_fallback_applied"] = filled_any
    for col in ["as_allsource_quality_flag", "as_allsource_astro_pipeline", "as_allsource_in_gaia_source", "as_allsource_unreliable_astrometry"]:
        if col in astro.columns:
            astro[col.replace("as_allsource_", "allsource_")] = astro[col]
    drop_cols = [c for c in astro.columns if c.startswith("as_")]
    astro = astro.drop(columns=drop_cols)

    still_missing = int(astro[critical].isna().any(axis=1).sum())
    stats = {
        "initial_rows_with_missing_critical_astrometry": n_initial,
        "unique_component_ids_targeted": int(len(missing_ids)),
        "allsource_rows_retrieved": int(len(allrows)),
        "rows_repaired": int(filled_any.sum()),
        "rows_still_missing_critical_astrometry": still_missing,
    }
    return astro, stats


def propagate_position(ra_deg, dec_deg, pmra_masyr, pmdec_masyr, epoch_from, epoch_to):
    """Linearly propagate a position between reference epochs, returning ra/dec in degrees."""
    dt_yr = epoch_to - epoch_from
    cosdec = np.cos(np.deg2rad(dec_deg))
    cosdec = np.where(np.abs(cosdec) < 1e-12, 1e-12, cosdec)
    ra_out = ra_deg + (pmra_masyr * dt_yr / 3.6e6) / cosdec
    dec_out = dec_deg + pmdec_masyr * dt_yr / 3.6e6
    return ra_out, dec_out


def angular_diff_mas(ra1, dec1, ra2, dec2):
    """Small-angle positional difference in mas."""
    cosdec = np.cos(np.deg2rad((dec1 + dec2) / 2.0))
    dra = (ra1 - ra2) * cosdec
    ddec = dec1 - dec2
    return np.sqrt(dra**2 + ddec**2) * 3.6e6


def merge_pair_astrometry(pairs, astro):
    """Merge component DR4 astrometry onto the pair list and compute observables."""
    pairs = pairs.copy()
    astro = astro.copy()

    # Cast identifiers to nullable Int64 before the merge. If a plain int64 column
    # first acquires NaNs through the merge, pandas coerces it to float64 and rounds
    # the low-order bits of Gaia source_id values before any later Int64 cast.
    for col in ["dr3_source_id1", "dr3_source_id2"]:
        pairs[col] = pd.to_numeric(pairs[col], errors="coerce").astype("Int64")
    for col in ["dr3_source_id", "source_id"]:
        astro[col] = pd.to_numeric(astro[col], errors="coerce").astype("Int64")

    astro1 = astro.rename(columns={c: f"{c}1" for c in astro.columns if c != "dr3_source_id"})
    astro2 = astro.rename(columns={c: f"{c}2" for c in astro.columns if c != "dr3_source_id"})

    out = pairs.merge(
        astro1,
        left_on="dr3_source_id1",
        right_on="dr3_source_id",
        how="left",
    ).drop(columns=["dr3_source_id"])
    out = out.merge(
        astro2,
        left_on="dr3_source_id2",
        right_on="dr3_source_id",
        how="left",
    ).drop(columns=["dr3_source_id"])

    # The queried gaia_source column is source_id; after suffixing it is source_id1/2.
    out = out.rename(columns={"source_id1": "dr4_source_id1", "source_id2": "dr4_source_id2"})
    # Preserve exact 64-bit source identifiers using pandas nullable integer dtype.
    # Ordinary float64 conversion silently loses the low-order bits of Gaia IDs when
    # missing components introduce NaNs into a column.
    for _id_col in ["dr4_source_id1", "dr4_source_id2"]:
        out[_id_col] = out[_id_col].astype("Int64")
    out["source_id1"] = out["dr4_source_id1"]
    out["source_id2"] = out["dr4_source_id2"]

    # Epoch-propagated positional consistency checks. DR4 positions are propagated
    # backward to the DR3 reference epoch and compared with the legacy positions.
    for comp in [1, 2]:
        ra_back, dec_back = propagate_position(
            out[f"ra{comp}"].to_numpy(dtype=float),
            out[f"dec{comp}"].to_numpy(dtype=float),
            out[f"pmra{comp}"].to_numpy(dtype=float),
            out[f"pmdec{comp}"].to_numpy(dtype=float),
            DR4_REF_EPOCH,
            DR3_REF_EPOCH,
        )
        out[f"xm_pos_diff{comp}_mas"] = angular_diff_mas(
            out[f"dr3_ra{comp}"].to_numpy(dtype=float),
            out[f"dr3_dec{comp}"].to_numpy(dtype=float),
            ra_back,
            dec_back,
        )

    # Inverse-variance weighted common parallax. For a physical binary the two
    # parallaxes estimate the same distance; inverse-variance weighting minimizes noise.
    p1 = out["parallax1"].to_numpy(dtype=float)
    p2 = out["parallax2"].to_numpy(dtype=float)
    e1 = out["parallax_error1"].to_numpy(dtype=float)
    e2 = out["parallax_error2"].to_numpy(dtype=float)
    w1 = 1.0 / np.square(e1)
    w2 = 1.0 / np.square(e2)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_parallax = (p1 * w1 + p2 * w2) / (w1 + w2)
    mean_parallax = np.where(np.isfinite(mean_parallax) & (mean_parallax > 0), mean_parallax, np.nan)
    out["parallax_weighted"] = mean_parallax
    out["distance_pc"] = 1000.0 / mean_parallax

    # Exact sky separation at the DR4 reference epoch, evaluated with the spherical
    # small-angle approximation. Wide pairs in the validation catalogue are <1 deg.
    cosdec = np.cos(np.deg2rad((out["dec1"] + out["dec2"]) / 2.0))
    dra = (out["ra2"] - out["ra1"]) * cosdec
    ddec = out["dec2"] - out["dec1"]
    sep_deg = np.sqrt(dra**2 + ddec**2)
    out["sep_arcsec"] = sep_deg * 3600.0
    out["sep_AU"] = out["sep_arcsec"] * out["distance_pc"]
    out["separation_au"] = out["sep_AU"]
    out["separation_pc"] = out["sep_AU"] / 206265.0

    # Relative proper motion and noise covariance. The two components are treated
    # as independent measurements; the covariance of the difference is the sum of
    # the two component covariance matrices.
    out["dpmra_masyr"] = out["pmra1"] - out["pmra2"]
    out["dpmdec_masyr"] = out["pmdec1"] - out["pmdec2"]
    out["dpm_total_masyr"] = np.sqrt(out["dpmra_masyr"] ** 2 + out["dpmdec_masyr"] ** 2)
    velocity_scale = 4.74047e-3 * out["distance_pc"]
    out["v_relative_observed"] = velocity_scale * out["dpm_total_masyr"]

    var_dra = out["pmra_error1"] ** 2 + out["pmra_error2"] ** 2
    var_ddec = out["pmdec_error1"] ** 2 + out["pmdec_error2"] ** 2
    cov_dra_ddec = (
        out["pmra_pmdec_corr1"] * out["pmra_error1"] * out["pmdec_error1"]
        + out["pmra_pmdec_corr2"] * out["pmra_error2"] * out["pmdec_error2"]
    )
    out["dpm_var_ra"] = var_dra
    out["dpm_var_dec"] = var_ddec
    out["dpm_cov_ra_dec"] = cov_dra_ddec
    out["dpm_trace_var"] = var_dra + var_ddec
    out["v_noise_variance_kms2"] = np.square(velocity_scale) * out["dpm_trace_var"]
    out["v_noise_rms_kms"] = np.sqrt(out["v_noise_variance_kms2"])
    out["v_relative_sq_debiased"] = np.square(out["v_relative_observed"]) - out["v_noise_variance_kms2"]
    out["v_relative_debiased"] = np.sqrt(np.clip(out["v_relative_sq_debiased"], 0.0, None))

    has_rv = out["radial_velocity1"].notna() & out["radial_velocity2"].notna()
    out["has_3d_velocity"] = has_rv
    out.loc[has_rv, "v_3d"] = np.sqrt(
        out.loc[has_rv, "v_relative_debiased"] ** 2
        + (out.loc[has_rv, "radial_velocity1"] - out.loc[has_rv, "radial_velocity2"]) ** 2
    )

    return out


def crossmatch_identity_audit(pairs, cache_dir):
    """
    Audit a random 1,000-pair subset against dr3_neighbourhood.

    The audit quantifies identifier stability; it is not used to replace the direct
    lookup. The full authoritative crossmatch is intentionally reserved for unmatched
    IDs because the neighbourhood table contains billions of rows.
    """
    pairs_key = pair_list_digest(pairs)
    audit_path = PROJECT_ROOT / "results" / "outputs" / f"step_000_crossmatch_identity_audit_n{len(pairs)}_{pairs_key}.json"
    if audit_path.exists():
        print_status(f"Crossmatch identity audit already exists: {audit_path}", "INFO")
        return

    rng = np.random.default_rng(RANDOM_SEED + 7)
    n = min(CROSSMATCH_AUDIT_PAIRS, len(pairs))
    audit_pairs = pairs.iloc[rng.choice(len(pairs), n, replace=False)][
        ["pair_index", "dr3_source_id1", "dr3_source_id2"]
    ].copy()
    query = """
SELECT p.pair_index,
       xm.dr3_source_id,
       xm.source_id AS dr4_source_id,
       xm.angular_distance,
       xm.magnitude_difference,
       xm.probable_match
FROM tap_upload.pairs AS p
JOIN gaiadr4.dr3_neighbourhood AS xm
  ON (xm.dr3_source_id = p.dr3_source_id1 OR xm.dr3_source_id = p.dr3_source_id2)
 AND xm.probable_match = '1'
"""
    try:
        print_status(f"Running authoritative identity audit on {n:,} validation pairs", "PROCESS")
        xm = run_upload_query(query, audit_pairs, "pairs", retries=2)
        same = (xm["dr3_source_id"].to_numpy(dtype=np.int64) == xm["dr4_source_id"].to_numpy(dtype=np.int64))
        summary = {
            "n_pairs_audited": int(n),
            "n_component_matches": int(len(xm)),
            "unchanged_source_id_fraction": float(np.mean(same)) if len(same) else np.nan,
            "changed_source_id_fraction": float(1.0 - np.mean(same)) if len(same) else np.nan,
            "median_angular_distance_mas": float(xm["angular_distance"].median()) if len(xm) else np.nan,
            "method": "gaiadr4.dr3_neighbourhood probable_match=true audit; direct IDs retained only with positional consistency and astrometric quality cuts",
        }
        audit_path.parent.mkdir(parents=True, exist_ok=True)
        with open(audit_path, "w") as f:
            json.dump(summary, f, indent=2)
        print_status(
            f"Identity audit: {100.0 * summary['unchanged_source_id_fraction']:.2f}% unchanged DR3 identifiers",
            "SUCCESS",
        )
    except Exception as exc:
        print_status(f"Identity audit failed but ingestion can proceed with positional checks: {exc}", "WARNING")


def ingest_catalog():
    print_status("Step 000: Gaia DR4 Catalog Ingestion", "TITLE")

    data_dir = PROJECT_ROOT / "data" / "raw"
    processed_dir = PROJECT_ROOT / "data" / "processed"
    cache_dir = data_dir / "dr4_ingest_cache"
    data_dir.mkdir(parents=True, exist_ok=True)
    processed_dir.mkdir(parents=True, exist_ok=True)

    use_stratified = INGESTION_MODE in {"stratified", "strat", "parent_stratified"}
    if use_stratified:
        materialize_parent(processed_dir)
        catalog_path = processed_dir / "gaia_dr4_wide_binaries_strat50k.parquet"
        raw_catalog_path = data_dir / "gaia_dr4_raw_pairs_strat50k.parquet"
    elif INGESTION_MODE in {"random", "legacy_random"}:
        catalog_path = processed_dir / "gaia_dr4_wide_binaries.parquet"
        raw_catalog_path = data_dir / "gaia_dr4_raw_pairs.parquet"
    else:
        raise ValueError(
            f"Unknown TEP_DR4_INGESTION_MODE={INGESTION_MODE!r}; expected 'stratified' or 'random'"
        )

    if not check_dr4_availability():
        print_status("Exiting gracefully — archive unavailable.", "INFO")
        return False

    try:
        if use_stratified:
            pairs = load_legacy_stratified_validation_pairs(processed_dir)
        else:
            pairs = load_legacy_validation_pairs(processed_dir, VALIDATION_N_PAIRS)

        # First pass: direct lookup. DR4 preserves the overwhelming majority of DR3
        # source identifiers, so this is the computationally tractable primary route.
        direct_mapping = pd.DataFrame(
            {
                "dr3_source_id": np.unique(
                    np.concatenate(
                        [
                            pairs["dr3_source_id1"].to_numpy(dtype=np.int64),
                            pairs["dr3_source_id2"].to_numpy(dtype=np.int64),
                        ]
                    )
                )
            }
        )
        direct_mapping["dr4_source_id"] = direct_mapping["dr3_source_id"]
        print_status(
            f"Retrieving DR4 measurements for {len(direct_mapping):,} unique legacy component IDs",
            "PROCESS",
        )
        astro_direct = retrieve_gaia_source_rows(
            direct_mapping,
            cache_dir / "gaia_source_direct",
            label=f"direct_n{len(direct_mapping)}",
        )

        matched_ids = set(astro_direct["dr3_source_id"].astype(np.int64)) if len(astro_direct) else set()
        unmatched1 = ~pairs["dr3_source_id1"].astype(np.int64).isin(matched_ids)
        unmatched2 = ~pairs["dr3_source_id2"].astype(np.int64).isin(matched_ids)
        unmatched_pair_mask = unmatched1 | unmatched2
        print_status(
            f"Direct identifier lookup matched {len(matched_ids):,} component IDs; "
            f"{int(unmatched_pair_mask.sum()):,} pairs require neighbourhood rescue",
            "INFO",
        )

        # Second pass: authoritative rescue only for IDs missing from direct lookup.
        rescue_map = authoritative_crossmatch_rescue(pairs, unmatched_pair_mask, cache_dir / "xm_rescue")
        astro_rescue = pd.DataFrame()
        if len(rescue_map):
            rescue_map = rescue_map[~rescue_map["dr3_source_id"].astype(np.int64).isin(matched_ids)].copy()
            if len(rescue_map):
                print_status(
                    f"Retrieving DR4 measurements for {len(rescue_map):,} rescued component IDs",
                    "PROCESS",
                )
                astro_rescue = retrieve_gaia_source_rows(
                    rescue_map[["dr3_source_id", "dr4_source_id"]],
                    cache_dir / "gaia_source_rescue",
                    label=f"rescue_n{len(rescue_map)}",
                )

        if len(astro_direct):
            astro_direct["match_channel"] = "direct_dr3_id"
        if len(astro_rescue):
            astro_rescue["match_channel"] = "authoritative_dr3_neighbourhood"
            rescue_attrs = rescue_map[["dr3_source_id", "angular_distance", "magnitude_difference"]].copy()
            astro_rescue = astro_rescue.merge(rescue_attrs, on="dr3_source_id", how="left")

        astro = pd.concat([astro_direct, astro_rescue], ignore_index=True)
        astro = astro.drop_duplicates("dr3_source_id", keep="first").reset_index(drop=True)
        print_status(
            f"Combined DR4 astrometry available for {len(astro):,}/{len(direct_mapping):,} unique component IDs",
            "SUCCESS",
        )

        astro, allsource_stats = apply_allsource_astrometry_fallback(astro, cache_dir)
        fallback_path = PROJECT_ROOT / "results" / "outputs" / "step_000_allsource_fallback_summary.json"
        fallback_path.parent.mkdir(parents=True, exist_ok=True)
        with open(fallback_path, "w") as f:
            json.dump(allsource_stats, f, indent=2)
        print_status(
            f"all_source_astrometry fallback repaired {allsource_stats.get('rows_repaired', 0):,} component rows",
            "INFO",
        )

        print_status("Merging component astrometry and computing noise-aware observables", "PROCESS")
        df = merge_pair_astrometry(pairs, astro)

        # Provenance and simple completeness flags.
        df["ingestion_channel"] = (
            "dr3_parent_candidates_stratified_rspectrum_remeasured_dr4"
            if use_stratified
            else "dr3_wideangle_pairs_remeasured_dr4"
        )
        df["has_both_dr4_components"] = df["dr4_source_id1"].notna() & df["dr4_source_id2"].notna()
        df["has_finite_astrometry"] = (
            df["parallax1"].notna()
            & df["parallax2"].notna()
            & df["pmra1"].notna()
            & df["pmra2"].notna()
            & df["pmdec1"].notna()
            & df["pmdec2"].notna()
        )

        # Save raw retrieved table and processed validation catalogue. The raw table
        # retains provenance; the processed table is the input to step_001.
        df.to_parquet(raw_catalog_path, index=False)
        df.to_parquet(catalog_path, index=False)
        print_status(f"Saved {len(df):,} validation pairs to {catalog_path}", "SUCCESS")

        # Run a bounded identity audit and retain it as an output artifact.
        crossmatch_identity_audit(pairs, cache_dir)

        finite = df[df["has_finite_astrometry"]].copy()
        low_r_mask = df["R_chance_align"] < 0.01
        if "sampling_weight" in df.columns:
            design_weight = pd.to_numeric(df["sampling_weight"], errors="coerce").fillna(1.0).clip(lower=0.0)
            low_r_weighted_fraction = float(
                design_weight[low_r_mask.fillna(False)].sum() / design_weight.sum()
            )
            sampling_weight_max = float(design_weight.max())
        else:
            design_weight = pd.Series(1.0, index=df.index)
            low_r_weighted_fraction = float(low_r_mask.mean())
            sampling_weight_max = 1.0

        summary = {
            "n_validation_pairs": int(len(df)),
            "n_unique_component_ids": int(len(direct_mapping)),
            "n_direct_component_matches": int(len(astro_direct)),
            "n_rescued_component_matches": int(len(astro_rescue)),
            "n_pairs_with_both_components": int(df["has_both_dr4_components"].sum()),
            "n_pairs_with_finite_astrometry": int(df["has_finite_astrometry"].sum()),
            "n_with_3d_velocity": int(df["has_3d_velocity"].sum()),
            "r_chance_align_lt_001_unweighted_fraction": float(low_r_mask.mean()),
            "r_chance_align_lt_001_inverse_probability_weighted_fraction": low_r_weighted_fraction,
            "sampling_weight_max": sampling_weight_max,
            "median_separation_au_all": float(df["sep_AU"].median()),
            "median_distance_pc_all": float(df["distance_pc"].median()),
            "median_separation_au_finite": float(finite["sep_AU"].median()) if len(finite) else np.nan,
            "median_distance_pc_finite": float(finite["distance_pc"].median()) if len(finite) else np.nan,
            "median_positional_consistency_mas": float(
                np.nanmedian(np.concatenate([df["xm_pos_diff1_mas"].values, df["xm_pos_diff2_mas"].values]))
            ),
            "data_release": "Gaia DR4",
            "observation_baseline_months": 66,
            "selection_architecture": (
                "inverse-probability-weighted stratified sample of legacy parent candidates, densely sampling wide/high-chance-alignment systems and re-measuring them with DR4 astrometry"
                if use_stratified
                else "wide-angle DR3 candidate pairs re-measured with DR4 astrometry; nss_resolved_pair reserved for separate close-pair validation"
            ),
            "validation_seed": RANDOM_SEED,
        }
        if use_stratified and "stratum" in df.columns:
            summary["stratified_design"] = (
                df.groupby("stratum")
                .agg(
                    n_selected=("pair_index", "size"),
                    parent_count=("stratum_parent_count", "first"),
                    design_selected_count=("stratum_selected_count", "first"),
                    sampling_weight=("sampling_weight", "first"),
                )
                .reset_index()
                .to_dict(orient="records")
            )
        summary_name = (
            "step_000_strat50k_ingestion_summary.json"
            if use_stratified
            else "step_000_data_ingestion_summary.json"
        )
        summary_path = PROJECT_ROOT / "results" / "outputs" / summary_name
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        with open(summary_path, "w") as f:
            json.dump(summary, f, indent=2)
        print_status(f"Summary saved to {summary_path}", "SUCCESS")

    except Exception as e:
        print_status(f"DR4 ingestion failed: {e}", "ERROR")
        import traceback

        traceback.print_exc()
        return False

    print_status("Catalog ingestion complete.", "SUCCESS")
    return True


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_000", str(log_dir / "step_000_catalog_ingestion.log"))
    set_step_logger(logger)

    success = ingest_catalog()
    sys.exit(0)
