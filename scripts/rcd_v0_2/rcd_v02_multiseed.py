"""Multi-seed verification (5 independent Poisson seeds) of RCD v0.2 scaling exponents
across 1+1D, 2+1D, 3+1D, 4+1D Minkowski causal sets vs. KR 3-layer and ER-DAG(0.15)
at N = 128, 256, 512 (z = 1.0).
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import (
    build_er_dag,
    build_kr_poset,
    minkowski_sprinkling,
)
from rcd_v02_scaling import rc_v02_fast

SEEDS = (1, 2, 3, 4, 5)
NS = (128, 256, 512)


def build_geom(name: str, n: int, seed: int) -> np.ndarray:
    if name == "1+1D":
        return minkowski_sprinkling(n, 2, seed=seed)
    if name == "2+1D":
        return minkowski_sprinkling(n, 3, seed=seed)
    if name == "3+1D":
        return minkowski_sprinkling(n, 4, seed=seed)
    if name == "4+1D":
        return minkowski_sprinkling(n, 5, seed=seed)
    if name == "KR-3":
        return build_kr_poset(n, seed=seed)
    if name == "ER(0.15)":
        return build_er_dag(n, p=0.15, seed=seed)
    raise ValueError(name)


def fit_alpha(v128: float, v512: float) -> float:
    if v128 <= 1e-9 or v512 <= 1e-9:
        return 0.0
    return math.log(v512 / v128) / math.log(512.0 / 128.0)


def main() -> None:
    geoms = ("1+1D", "2+1D", "3+1D", "4+1D", "KR-3", "ER(0.15)")
    print(f"=== MULTI-SEED RCD v0.2 SCALING ({len(SEEDS)} seeds, N = 128 -> 256 -> 512, z = 1.0) ===")
    print(
        f"  {'Geometry':<10} | {'RC_ent(512) mean±sd':>20} | {'alpha(RC_ent)':>16} | "
        f"{'alpha(RC_ent*√k)':>18} | {'RC_wide(512)':>14}"
    )
    print("  " + "-" * 90)

    for g in geoms:
        ent512, wide512 = [], []
        a_ent, a_deg = [], []
        for s in SEEDS:
            m128 = rc_v02_fast(build_geom(g, 128, s), z=1.0)
            m512 = rc_v02_fast(build_geom(g, 512, s), z=1.0)
            ent512.append(m512["rc_ent"])
            wide512.append(m512["rc_wide"])
            a_ent.append(fit_alpha(m128["rc_ent"], m512["rc_ent"]))
            a_deg.append(fit_alpha(m128["rc_ent_deg"], m512["rc_ent_deg"]))

        print(
            f"  {g:<10} | {np.mean(ent512):>9.2f} ± {np.std(ent512):<8.2f} | "
            f"{np.mean(a_ent):>+7.3f} ± {np.std(a_ent):<6.3f} | "
            f"{np.mean(a_deg):>+8.3f} ± {np.std(a_deg):<7.3f} | "
            f"{np.mean(wide512):>6.2f} ± {np.std(wide512):<5.2f}"
        )


if __name__ == "__main__":
    main()
