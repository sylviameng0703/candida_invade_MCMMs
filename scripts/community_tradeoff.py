from __future__ import annotations
import logging
import re
import time
from pathlib import Path
import micom
import numpy as np
import pandas as pd
from micom import load_pickle
from micom.workflows import workflow
from tqdm import tqdm
micom.logger.setLevel(logging.ERROR)
LOGGER = micom.logger

# Paths and parameters
PROJECT_ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = PROJECT_ROOT / 'data_outputs/main_models'
RESULTS_DIR = PROJECT_ROOT / 'data_outputs/main_results'
CONDITION_LABEL = 'invade0.1_GVM_anaerobic'
tradeoffs = [0.8]
max_procs = 16


def parse_pickle_name(path: Path) -> tuple[str, str]:
    stem = path.stem
    if "_" not in stem:
        return stem, "unknown"
    sample, condition = stem.split("_", 1)
    condition = re.sub(r"-?invaded$", "", condition)
    return sample, condition


def calc_tradeoff(args) -> dict | None:
    model_file, fraction = args
    model_file = Path(model_file)
    sample, condition = parse_pickle_name(model_file)
    try:
        print(f"[TRADEOFF] {sample} | {condition} | fraction={fraction}")
        community = load_pickle(model_file)
        abundances = community.abundances.copy()
        community.taxa = list(abundances.index.values)

        solution = community.cooperative_tradeoff(
            fraction=fraction,
            fluxes=True,
            pfba=True,
            rtol=1e-4,
            atol=1e-5,
        )

        rates = solution.members[["growth_rate", "abundance"]].copy()
        rates = rates.drop("medium", errors="ignore")
        rates.loc["community", :] = [solution.growth_rate, rates["abundance"].sum()]
        rates["sample"] = sample
        rates["condition"] = condition
        rates["tradeoff"] = fraction

        fluxes = solution.fluxes.copy()
        fluxes["sample"] = sample
        fluxes["condition"] = condition
        fluxes["tradeoff"] = fraction
        return {"rates": rates, "fluxes": fluxes}
    except Exception as err:
        LOGGER.error("Issue with %s: %r", model_file, err)
        return None


if __name__ == "__main__":
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    files = sorted(MODEL_DIR.glob('*.pickle'))
    tasks = [(path, tradeoff) for path in files for tradeoff in tradeoffs]
    print('=== MICOM invade cooperative tradeoff started ===')
    print(f'Models: {len(files)} | Tasks: {len(tasks)} | Threads: {max_procs}')
    started = time.time()
    results = workflow(calc_tradeoff, tasks, max_procs)
    all_rates = []
    all_fluxes = []
    for (i, result) in enumerate(tqdm(results, total=len(tasks), desc='Collecting results')):
        if result is None:
            LOGGER.warning('No result for task %s', tasks[i])
            continue
        all_rates.append(result['rates'])
        all_fluxes.append(result['fluxes'])
    today = f"{pd.Timestamp('today'):%Y%m%d}"
    tradeoff_label = '-'.join((str(x).replace('.', 'p') for x in tradeoffs))
    if all_rates:
        rates = pd.concat(all_rates, sort=False)
        rates_path = RESULTS_DIR / f'{today}_{CONDITION_LABEL}_growth_rates_tradeoff{tradeoff_label}_pfba.pkl'
        rates.to_pickle(rates_path)
        print(f'Saved growth rates: {rates_path}')
    else:
        print('[WARN] No growth rates collected.')
    if all_fluxes:
        fluxes = pd.concat(all_fluxes, sort=False)
        fluxes_path = RESULTS_DIR / f'{today}_{CONDITION_LABEL}_fluxes_tradeoff{tradeoff_label}_pfba.pkl'
        fluxes.to_pickle(fluxes_path)
        print(f'Saved fluxes: {fluxes_path}')
    else:
        print('[WARN] No fluxes collected.')
    print(f'Elapsed: {time.time() - started:.1f}s')
