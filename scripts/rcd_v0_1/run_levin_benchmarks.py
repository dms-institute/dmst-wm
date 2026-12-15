"""Reproducible Levin-lab dataset benchmarks for RCD v0.1.

Evaluates RCD v0.1 across three Michael Levin lab datasets (when present locally):
  1. Biswas, Manicka, Hoel & Levin (2021) — 35 BioModels GRNs (from tame-wm/tests/grn_rcd)
  2. Pigozzi, Goldstein & Levin (2025, Comm. Biology) — 11 matched BioModels (808 circuits)
  3. Zhang, Goldstein & Levin (2023/2024) — live cell_research sorting trajectories
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
import threading
from collections import defaultdict
from pathlib import Path

import numpy as np

from rcd_core import estimate_step_operator_ridge, non_backtracking_powers, powers_from_step, rcd_v01


def spearman(x: list[float], y: list[float]) -> float:
    xa, ya = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ok = np.isfinite(xa) & np.isfinite(ya)
    xa, ya = xa[ok], ya[ok]
    if len(xa) < 3:
        return float("nan")

    def rankdata(arr):
        order = np.argsort(arr)
        ranks = np.empty(len(arr), dtype=float)
        i = 0
        while i < len(arr):
            j = i
            while j + 1 < len(arr) and arr[order[j + 1]] == arr[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                ranks[order[k]] = avg
            i = j + 1
        return ranks

    rx, ry = rankdata(xa), rankdata(ya)
    rx -= rx.mean()
    ry -= ry.mean()
    d = math.sqrt(float(np.sum(rx ** 2) * np.sum(ry ** 2)))
    return float(np.sum(rx * ry) / d) if d > 0 else 0.0


def auroc(scores: list[float], labels: list[int]) -> float:
    pos = [s for s, y in zip(scores, labels) if y == 1]
    neg = [s for s, y in zip(scores, labels) if y == 0]
    if not pos or not neg:
        return float("nan")
    return sum((1.0 if p > n else (0.5 if p == n else 0.0)) for p in pos for n in neg) / (len(pos) * len(neg))


def eval_biswas_grns(grn_dir: Path) -> dict[str, dict[str, float]]:
    if not (grn_dir / "graphs.json").exists():
        print(f"[skip] Biswas GRN data not found at {grn_dir}")
        return {}

    print("=== 1. BISWAS, MANICKA, HOEL & LEVIN (2021) — 35 BIOMODELS GRNs ===")
    graphs = json.loads((grn_dir / "graphs.json").read_text())
    with (grn_dir / "results/grn_predictors.csv").open() as f:
        rows = list(csv.DictReader(ln for ln in f if not ln.startswith("#")))

    per_model: dict[str, dict[str, float]] = {}
    preds: dict[str, list[float]] = defaultdict(list)
    tot_mem, n_types, mem_frac, has_assoc = [], [], [], []

    for r in rows:
        mid = r["model"]
        g = graphs[mid]
        n = g["n"]
        A = np.zeros((n, n), dtype=float)
        for u, v in g["edges"]:
            if u != v:
                A[v, u] = 1.0
        K_nb, dm = non_backtracking_powers(A, lmax=6)
        rc_nb, rcd_u, _, _ = rcd_v01(K_nb, K_direct=A, direct_mask=dm)

        per_model[mid] = {
            "rcd_v01_nb": rcd_u,
            "rc_v01_nb": rc_nb,
            "old_rcd": float(r["rcd"]),
            "n_nodes": float(r["n_nodes"]),
            "n_edges": float(r["n_edges"]),
            "mean_degree": float(r["mean_degree"]),
            "density": float(r["density"]),
            "largest_scc": float(r["largest_scc"]),
        }
        for k, v in per_model[mid].items():
            preds[k].append(v)
        tot_mem.append(float(r["total_memory"]))
        n_types.append(float(r["n_types"]))
        mem_frac.append(float(r["memory_fraction"]))
        has_assoc.append(int(float(r["has_associative"])))

    print(f"  {'Predictor':<14} | {'rho(tot_mem)':>12} | {'rho(n_types)':>12} | {'rho(mem_frac)':>13} | {'AUROC(assoc)':>12}")
    print("  " + "-" * 74)
    for k in ["rcd_v01_nb", "rc_v01_nb", "old_rcd", "n_nodes", "n_edges", "mean_degree", "density", "largest_scc"]:
        v = preds[k]
        print(
            f"  {k:<14} | {spearman(v, tot_mem):>+12.4f} | {spearman(v, n_types):>+12.4f} | "
            f"{spearman(v, mem_frac):>+13.4f} | {auroc(v, has_assoc):>12.4f}"
        )
    return per_model


def eval_pigozzi(pigozzi_file: Path, per_model: dict[str, dict[str, float]]):
    if not pigozzi_file.exists() or not per_model:
        print(f"[skip] Pigozzi table not found at {pigozzi_file}")
        return

    print("\n=== 2. PIGOZZI, GOLDSTEIN & LEVIN (2025) — MATCHED BIOMODELS (808 CIRCUITS) ===")
    with pigozzi_file.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter=";"))

    by_model: dict[str, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    for r in rows:
        mid = r["model_id"].strip()
        if mid not in per_model:
            continue
        for m in ("synergy", "causation", "redundancy", "integrated"):
            for ph in ("relax", "test"):
                s = r.get(f"{m}.{ph}", "")
                if s and s.lower() != "nan":
                    by_model[mid][f"{m}.{ph}"].append(float(s))
            rs, ts = r.get(f"{m}.relax", ""), r.get(f"{m}.test", "")
            if rs and ts and rs.lower() != "nan" and ts.lower() != "nan":
                by_model[mid][f"{m}.shift"].append(float(ts) - float(rs))

    mids = sorted(by_model.keys(), key=int)
    print(f"  Matched BioModels: n = {len(mids)}")
    for key in ("synergy.shift", "synergy.test", "redundancy.relax", "integrated.relax"):
        xs, xo, ys = [], [], []
        for mid in mids:
            vals = by_model[mid].get(key, [])
            if vals:
                xs.append(per_model[mid]["rcd_v01_nb"])
                xo.append(per_model[mid]["old_rcd"])
                ys.append(float(np.median(vals)))
        print(f"  {key:<18}: rho(rcd_v01_nb)={spearman(xs, ys):+.4f} | rho(old_rcd)={spearman(xo, ys):+.4f} (n={len(ys)})")


def eval_cell_sorting(cell_dir: Path):
    if not cell_dir.is_dir():
        print(f"[skip] cell_research not found at {cell_dir}")
        return

    print("\n=== 3. ZHANG, GOLDSTEIN & LEVIN (2023/2024) — LIVE CELL SORTING ===")
    if str(cell_dir) not in sys.path:
        sys.path.insert(0, str(cell_dir))
    from modules.multithread.BubbleSortCell import BubbleSortCell
    from modules.multithread.CellGroup import CellGroup, GroupStatus
    from modules.multithread.InsertionSortCell import InsertionSortCell
    from modules.multithread.MultiThreadCell import CellStatus
    from modules.multithread.SelectionSortCell import SelectionSortCell
    from modules.multithread.StatusProbe import StatusProbe

    cls_map = {"bubble": BubbleSortCell, "insertion": InsertionSortCell, "selection": SelectionSortCell}

    def run_traj(algo: str, n: int = 18, seed: int = 1, frozen_pos: int | None = None) -> np.ndarray:
        rng = random.Random(seed)
        random.seed(seed)
        vals = list(range(n))
        rng.shuffle(vals)
        lock = threading.Lock()
        cells, probe = [], StatusProbe()
        left, right = (0, 1), (n - 1, 1)
        for i, v in enumerate(vals):
            a_name = algo if algo != "chimeric_bs" else ("bubble" if i % 2 == 0 else "selection")
            c = cls_map[a_name](
                i + 1, v, lock, (i, 1), cells, left, right, probe,
                disable_visualization=True, swapping_count=[0], export_steps=[],
            )
            if frozen_pos is not None and i == frozen_pos:
                c.status = CellStatus.FREEZE
            cells.append(c)
        grp = CellGroup(cells, cells, 0, left, right, GroupStatus.ACTIVE, lock, 10**9, 10**9)
        for c in cells:
            c.group = grp
        for _ in range(800):
            for _ in range(n):
                c = rng.choice(cells)
                if c.status == CellStatus.ACTIVE:
                    c.move()
            if all(c.status != CellStatus.ACTIVE or not c.should_move() for c in cells):
                break
        return np.asarray([np.asarray(vals, dtype=float)] + [np.asarray(s, dtype=float) for s in probe.sorting_steps])

    def obs_rcd(X: np.ndarray) -> tuple[float, float, float]:
        if len(X) < 20:
            return 0.0, 0.0, 0.0
        A_hat = estimate_step_operator_ridge(X, lam=0.5, thresh_sigma=2.5, use_diff=True)
        np.fill_diagonal(A_hat, 0.0)
        K_l, dm = powers_from_step(A_hat, lmax=6)
        rc, rcd, _, rk = rcd_v01(K_l, K_direct=A_hat, direct_mask=dm)
        return rc, rcd, rk

    for label, algo, frozen in [
        ("SelectionSort (intact)", "selection", None),
        ("Chimeric Bubble+Selection", "chimeric_bs", None),
        ("BubbleSort + frozen wall (pos 9)", "bubble", 9),
        ("BubbleSort (intact)", "bubble", None),
        ("InsertionSort (intact)", "insertion", None),
    ]:
        rcs, rcds, rks = [], [], []
        for s in range(1, 6):
            rc, rcd, rk = obs_rcd(run_traj(algo, n=18, seed=s, frozen_pos=frozen))
            rcs.append(rc)
            rcds.append(rcd)
            rks.append(rk)
        print(f"  {label:<34}: RC={np.mean(rcs):.4f}, RCD={np.mean(rcds):.5f}, eff_rank={np.mean(rks):.2f}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grn-dir", type=Path, default=Path.home() / "Projects/DMS_Institute_GitHub/tame-wm/tests/grn_rcd")
    p.add_argument(
        "--pigozzi-file",
        type=Path,
        default=Path.home() / "Projects/TAME_WM/tests/third_party/IntegratedInformationGeneRegulation/final.txt",
    )
    p.add_argument(
        "--cell-dir",
        type=Path,
        default=Path.home() / "Projects/TAME_WM/tests/third_party/cell_research",
    )
    args = p.parse_args()
    pm = eval_biswas_grns(args.grn_dir)
    eval_pigozzi(args.pigozzi_file, pm)
    eval_cell_sorting(args.cell_dir)


if __name__ == "__main__":
    main()
