#!/usr/bin/env python3
"""
thin_xyz.py — thin (subsample) an ASE-readable trajectory by keeping every Nth frame.

Positional args:
  1) in_path   input .xyz/.extxyz containing multiple frames
  2) out_path  output .xyz/.extxyz
  3) stride    optional, keep every stride-th frame (default: 10)

Examples:
  ./thin_xyz.py in.xyz out.xyz
  ./thin_xyz.py in.xyz out.xyz 25
"""

import argparse
from ase.io import iread, write


def main() -> None:
    p = argparse.ArgumentParser(
        description="Thin (subsample) a multi-frame XYZ/EXTXYZ by keeping every Nth frame."
    )
    p.add_argument("in_path", help="Input trajectory file (e.g. .xyz, .extxyz)")
    p.add_argument("out_path", help="Output trajectory file (e.g. .xyz, .extxyz)")
    p.add_argument(
        "stride",
        nargs="?",
        type=int,
        default=10,
        help="Keep every stride-th frame (default: 10)",
    )
    args = p.parse_args()

    if args.stride <= 0:
        raise SystemExit("stride must be a positive integer")

    first = True
    for i, atoms in enumerate(iread(args.in_path, index=":")):
        if i % args.stride != 0:
            continue
        write(args.out_path, atoms, append=not first)
        first = False


if __name__ == "__main__":
    main()
