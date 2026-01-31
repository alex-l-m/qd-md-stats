#!/usr/bin/env python3
"""
Extract Cd/Se bond-angle samples from an XYZ trajectory and write a CSV
with one angle per row.

- Neighbor-finding: ASE neighbor_list (distance cutoff)
- Geometry: MDAnalysis calc_angles + calc_bonds (vectorized, C-accelerated)

Angles produced:
  - Se-Cd-Se  (center Cd, neighbors Se)
  - Cd-Se-Cd  (center Se, neighbors Cd)

No PBC assumed.

Output columns:
  frame, angle_type,
  center_index, center_symbol,
  nbr1_index, nbr1_symbol,
  nbr2_index, nbr2_symbol,
  angle_deg,
  r_center_nbr1, r_center_nbr2, r_nbr1_nbr2
"""

import argparse

import numpy as np
import pandas as pd
from ase.io import iread
from ase.neighborlist import neighbor_list
from MDAnalysis.lib.distances import calc_angles, calc_bonds


def triplets_from_edges(center: np.ndarray, neighbor: np.ndarray) -> np.ndarray:
    """
    Given an edge list (center[k] -> neighbor[k]), build all unordered neighbor-pairs
    around each center as triplets [nbr1, center, nbr2].

    Note: An ADF inherently requires O(k^2) neighbor-pairs per center. We avoid
    explicit Python combinations by using np.triu_indices().
    """
    if center.size == 0:
        return np.empty((0, 3), dtype=np.int32)

    # Sort by center so each center's neighbors are contiguous.
    o = np.argsort(center)
    center = center[o].astype(np.int32, copy=False)
    neighbor = neighbor[o].astype(np.int32, copy=False)

    # Split neighbor array into per-center groups.
    unique_centers, start = np.unique(center, return_index=True)
    groups = np.split(neighbor, start[1:])

    blocks = []
    for c, nbrs in zip(unique_centers, groups):
        nbrs = np.unique(nbrs)  # dedupe (in case ASE returns pairs both ways)
        if nbrs.size < 2:
            continue
        a, b = np.triu_indices(nbrs.size, k=1)  # all unordered pairs
        blocks.append(
            np.stack(
                [nbrs[a], np.full(a.size, c, dtype=np.int32), nbrs[b]],
                axis=1,
            )
        )

    return np.concatenate(blocks, axis=0) if blocks else np.empty((0, 3), dtype=np.int32)


def angles_df(frame: int,
              angle_type: str,
              center_symbol: str,
              nbr_symbol: str,
              triplets: np.ndarray,
              pos: np.ndarray) -> pd.DataFrame | None:
    """Compute angles + distances in bulk for triplets [nbr1, center, nbr2]."""
    if triplets.size == 0:
        return None

    nbr1, center, nbr2 = triplets.T
    p1 = pos[nbr1]
    pc = pos[center]
    p2 = pos[nbr2]

    # MDAnalysis returns radians; convert once.
    ang_deg = np.degrees(calc_angles(p1, pc, p2))
    r1 = calc_bonds(pc, p1)
    r2 = calc_bonds(pc, p2)
    r12 = calc_bonds(p1, p2)

    n = triplets.shape[0]
    return pd.DataFrame({
        "frame": np.full(n, frame, dtype=np.int32),
        "angle_type": np.full(n, angle_type),
        "center_index": center,
        "center_symbol": np.full(n, center_symbol),
        "nbr1_index": nbr1,
        "nbr1_symbol": np.full(n, nbr_symbol),
        "nbr2_index": nbr2,
        "nbr2_symbol": np.full(n, nbr_symbol),
        "angle_deg": ang_deg,
        "r_center_nbr1": r1,
        "r_center_nbr2": r2,
        "r_nbr1_nbr2": r12,
    })


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("xyz", help="Input XYZ trajectory")
    ap.add_argument("out", help="Output CSV")
    ap.add_argument("--cutoff", type=float, default=3.4, help="Cd–Se neighbor cutoff (Å)")
    args = ap.parse_args()

    # Dict cutoff: ASE will keep ONLY Cd–Se pairs within cutoff.
    # Ligands and Cd–Cd / Se–Se never appear in (i, j), so we don’t need to filter them.
    cdse_cut = {("Cd", "Se"): args.cutoff}

    wrote_header = False

    for frame, atoms in enumerate(iread(args.xyz, index=":")):

        symbols = np.asarray(atoms.get_chemical_symbols())
        pos = atoms.get_positions().astype(np.float32, copy=False)

        # Neighbor pairs within cutoff, restricted to Cd–Se by cdse_cut
        i, j = neighbor_list("ij", atoms, cdse_cut, self_interaction=False)
        if i.size == 0:
            continue

        # Convert each pair to “Cd index” and “Se index”
        i_is_cd = (symbols[i] == "Cd")
        cd = np.where(i_is_cd, i, j).astype(np.int32, copy=False)
        se = np.where(i_is_cd, j, i).astype(np.int32, copy=False)

        # Build triplets for each angle type
        t_scs = triplets_from_edges(center=cd, neighbor=se)  # Se-Cd-Se (center Cd)
        t_csc = triplets_from_edges(center=se, neighbor=cd)  # Cd-Se-Cd (center Se)

        dfs = [
            angles_df(frame, "Se-Cd-Se", "Cd", "Se", t_scs, pos),
            angles_df(frame, "Cd-Se-Cd", "Se", "Cd", t_csc, pos),
        ]
        dfs = [d for d in dfs if d is not None]
        if not dfs:
            continue

        out = pd.concat(dfs, ignore_index=True)
        out.to_csv(
            args.out,
            mode=("w" if not wrote_header else "a"),
            header=(not wrote_header),
            index=False,
        )
        wrote_header = True

    print(f"Done: {args.out}")


if __name__ == "__main__":
    main()
