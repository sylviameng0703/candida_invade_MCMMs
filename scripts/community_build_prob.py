from __future__ import annotations
import datetime as dt
import logging
import traceback
from pathlib import Path
import micom
import numpy as np
import pandas as pd
from micom import Community
from micom.workflows import workflow
micom.logger.setLevel(logging.ERROR)

# Paths and parameters
PROJECT_ROOT = Path(__file__).resolve().parents[1]
TAXONOMY_FILE = PROJECT_ROOT / 'model_inputs/taxonomy_0.1cal-0.5crispatus_species.csv'
MEDIA_FILE = PROJECT_ROOT / 'model_inputs/GVM_species_anaerobic_final_medium.csv'
OUT_DIR = PROJECT_ROOT / 'model_runs/addon_0p5_models'
PATH_AGORA = Path('/path/to/AGORA201')
PATH_FUNGI = Path('/path/to/mapped_models')
PREFIX = '0.1cal-0.5crispatus'
MIN_ABUNDANCE = 5e-5
max_procs = 10


def split_model_files(value) -> list[str]:
    if pd.isna(value):
        return []
    return [x.strip() for x in str(value).split("|") if x.strip()]


def resolve_model_paths(row: pd.Series, bacteria_dir: Path = PATH_AGORA, fungi_dir: Path = PATH_FUNGI) -> list[str]:
    if row["Kingdom"] == "Bacteria":
        base = bacteria_dir
    elif row["Kingdom"] == "Fungi":
        base = fungi_dir
    else:
        return []
    return [str(base / name) for name in split_model_files(row["file"])]


def load_taxonomy(path: Path, min_abundance: float, bacteria_dir: Path = PATH_AGORA, fungi_dir: Path = PATH_FUNGI) -> pd.DataFrame:
    taxonomy = pd.read_csv(path)
    required = {"sample_id", "Kingdom", "Species", "abundance", "file"}
    missing = required - set(taxonomy.columns)
    if missing:
        raise ValueError(f"taxonomy is missing required columns: {sorted(missing)}")

    taxonomy = taxonomy.copy()
    taxonomy["abundance"] = pd.to_numeric(taxonomy["abundance"], errors="coerce").fillna(0.0)
    taxonomy = taxonomy[taxonomy["abundance"] > min_abundance].copy()
    taxonomy["file"] = taxonomy.apply(resolve_model_paths, axis=1, bacteria_dir=bacteria_dir, fungi_dir=fungi_dir)
    taxonomy["n_model_files"] = taxonomy["file"].map(len)

    missing_paths = taxonomy["n_model_files"].eq(0).sum()
    if missing_paths:
        print(f"[WARN] {missing_paths} rows have no resolved model paths.")
    return taxonomy[taxonomy["n_model_files"] > 0].copy()


def load_medium(path: Path) -> pd.Series:
    medium = pd.read_csv(path)
    required = {"reaction", "flux"}
    missing = required - set(medium.columns)
    if missing:
        raise ValueError(f"medium is missing required columns: {sorted(missing)}")
    medium["flux"] = pd.to_numeric(medium["flux"], errors="coerce").fillna(0.0)
    return medium.set_index("reaction")["flux"]


def build_and_save(args) -> dict | None:
    sample_id, tax, prefix, out_dir, medium_flux = args
    out_dir = Path(out_dir)
    output = out_dir / f"{sample_id}_{prefix}-invaded.pickle"

    if output.exists():
        print(f"[SKIP] {sample_id}: {output.name} exists.", flush=True)
        return None

    started = dt.datetime.now()
    try:
        print(f"[BUILD] {sample_id} | taxa={len(tax)}", flush=True)
        tax = tax.drop(columns=["n_model_files"], errors="ignore").copy()
        community = Community(tax, id=str(sample_id), progress=False)

        exchange_ids = pd.Index([r.id for r in community.exchanges])
        medium = medium_flux.reindex(exchange_ids).dropna()
        community.medium = medium
        community.to_pickle(output)

        seconds = (dt.datetime.now() - started).total_seconds()
        print(f"[OK] {sample_id}: {output} ({seconds:.1f}s)", flush=True)
        return None
    except Exception as err:
        print(f"[ERROR] {sample_id}: {type(err).__name__} - {err}", flush=True)
        print(traceback.format_exc(limit=3), flush=True)
        return None


def make_build_summary(samples: np.ndarray, taxonomy: pd.DataFrame, out_dir: Path, prefix: str) -> pd.DataFrame:
    rows = []
    for sample in samples:
        output = out_dir / f"{sample}_{prefix}-invaded.pickle"
        rows.append(
            {
                "sample_id": sample,
                "status": "exists" if output.exists() else "missing_or_error",
                "n_taxa": len(taxonomy[taxonomy["sample_id"] == sample]),
                "output": str(output),
            }
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    taxonomy = load_taxonomy(TAXONOMY_FILE, MIN_ABUNDANCE, PATH_AGORA, PATH_FUNGI)
    medium_flux = load_medium(MEDIA_FILE)
    samples = np.array(sorted(taxonomy['sample_id'].unique()))
    tasks = [(sample, taxonomy[taxonomy['sample_id'] == sample].copy(), PREFIX, OUT_DIR, medium_flux) for sample in samples]
    print('=== MICOM invade community build started ===', flush=True)
    print(f'Taxonomy rows: {len(taxonomy)}', flush=True)
    print(f'Samples: {len(samples)} | Threads: {max_procs}', flush=True)
    print(f'Output: {OUT_DIR}', flush=True)
    workflow(build_and_save, tasks, max_procs)
    summary = make_build_summary(samples, taxonomy, OUT_DIR, PREFIX)
    summary_file = OUT_DIR / f'build_summary_{PREFIX}_invaded.csv'
    summary.to_csv(summary_file, index=False)
    print('=== DONE ===', flush=True)
    if summary.empty:
        print('No new samples were built.', flush=True)
    else:
        print(summary['status'].value_counts(dropna=False).to_string(), flush=True)
    print(f'Summary: {summary_file}', flush=True)
