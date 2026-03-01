"""Utilities to compare MATLAB outputs with Python recomputations."""
from __future__ import annotations

from pathlib import Path
from typing import Dict

import numpy as np
import warnings
from scipy.stats import spearmanr, ConstantInputWarning

from ..fcn.partition_distance import partition_distance
from ..utils.io import load_mat


def compare_anneal_outputs(matlab_path: Path, data_dir: Path) -> Dict[str, np.ndarray]:
    matlab = load_mat(matlab_path)
    data = load_mat(data_dir / 'grandaverage_HCP.mat')
    yeo = load_mat(data_dir / 'yeo7_200.mat')

    yeo7 = np.array(yeo['yeo7'], dtype=int).reshape(-1)
    randorder = np.array(matlab['randorder'], dtype=int).reshape(-1) - 1
    yeo7r = yeo7[randorder]

    results: Dict[str, np.ndarray] = {}

    comm_sim = np.array(matlab['comm_sim']).reshape(-1)
    sim2yeo = np.array(matlab['sim2yeo']).reshape(-1)
    sim2yeo_max = np.array(matlab['sim2yeo_max']).reshape(-1)
    TCO_rat = np.array(matlab['TCO_rat']).reshape(-1)
    TCI_rat = np.array(matlab['TCI_rat']).reshape(-1)
    cost_all = np.array(matlab['cost_out_all'], dtype=float)
    Obc_all = np.array(matlab['Obc_all'], dtype=float)
    Ibc_all = np.array(matlab['Ibc_all'], dtype=float)
    partitions_all = np.array(matlab['C_out_all'], dtype=int)

    calc_comm = [0.0]
    calc_sim2yeo = [0.0]
    calc_sim2yeo_max = [0.0]
    calc_TCO = [0.0]
    calc_TCI = [0.0]
    calc_cc = [0.0]

    for numclust in range(2, partitions_all.shape[2] + 1):
        idx = numclust - 1
        partitions = partitions_all[:, :, idx]
        if not partitions.any():
            calc_comm.append(0.0)
            calc_sim2yeo.append(0.0)
            calc_sim2yeo_max.append(0.0)
            calc_TCO.append(0.0)
            calc_TCI.append(0.0)
            calc_cc.append(0.0)
            continue
        vi, mi = partition_distance(partitions)
        mask = np.triu(np.ones(mi.shape, dtype=bool), 1)
        calc_comm.append(float(mi[mask].mean()))

        _, mi_yeo = partition_distance(partitions, yeo7r)
        calc_sim2yeo.append(float(mi_yeo.mean()))
        max_idx = int(np.argmax(cost_all[:, idx]))
        calc_sim2yeo_max.append(float(mi_yeo[max_idx]))

        max_cost = float(cost_all[max_idx, idx])
        denom_obc = Obc_all[max_idx, idx]
        denom_ibc = Ibc_all[max_idx, idx]
        calc_TCO.append(max_cost / denom_obc if denom_obc != 0 else float('inf'))
        calc_TCI.append(max_cost / denom_ibc if denom_ibc != 0 else float('inf'))

        with warnings.catch_warnings():
            warnings.simplefilter('ignore', ConstantInputWarning)
            rho, _ = spearmanr(cost_all[:, idx], Obc_all[:, idx])
        calc_cc.append(float(rho))
    
    calc_comm = np.array(calc_comm)
    calc_sim2yeo = np.array(calc_sim2yeo)
    calc_sim2yeo_max = np.array(calc_sim2yeo_max)
    calc_TCO = np.array(calc_TCO)
    calc_TCI = np.array(calc_TCI)
    calc_cc = np.array(calc_cc)

    results['comm_sim_diff'] = calc_comm - comm_sim
    results['sim2yeo_diff'] = calc_sim2yeo - sim2yeo
    results['sim2yeo_max_diff'] = calc_sim2yeo_max - sim2yeo_max

    mask_finite = np.isfinite(calc_TCO) & np.isfinite(TCO_rat)
    mask_both_inf = np.isinf(calc_TCO) & np.isinf(TCO_rat)
    tco_diff = np.full_like(calc_TCO, np.nan, dtype=float)
    tco_diff[mask_finite] = calc_TCO[mask_finite] - TCO_rat[mask_finite]
    tco_diff[mask_both_inf] = 0.0
    results['TCO_rat_diff'] = tco_diff

    results['TCI_rat_diff'] = calc_TCI - TCI_rat
    results['spearman_recomputed'] = calc_cc

    return results


def main() -> None:
    base = Path(__file__).resolve().parents[3]
    matlab_path = base / 'src' / 'out' / 'optimized_comm' / 'anneal_comm_100iter.mat'
    data_dir = base / 'src' / 'mat'
    results = compare_anneal_outputs(matlab_path, data_dir)
    for key, values in results.items():
        print(key, np.round(values, 6))


if __name__ == '__main__':
    main()
