#!/usr/bin/env python3
# /// script
# requires-python = ">=3.9"
# dependencies = ["numpy"]
# ///
"""
Map a ChlamyAnnotations STAR file from the superseded to the current EMPIAR-11830 tomograms (rigid transforms).

realigned/transforms_rigid.tsv holds one rigid transform per replaced tomogram (EMPIAR-11830 numbers 1-712 that have
picks in ChlamyAnnotations). It maps a point of the superseded tomogram to the same point of the current one:

    X_current = R @ X_superseded + t        (x, y, z in unbinned pixels, 1.96 A, as rlnCoordinateX/Y/Z)

and an orientation (RELION's rotation matrix A of rlnAngleRot, rlnAngleTilt, rlnAnglePsi) to

    A_current = R @ A_superseded

This script applies them to the rows of a STAR file. A row is changed only if its tomogram (rlnTomoName = tomo_0433
for tomogram 433) is in the table with volume_changed = True. All other rows, and all other columns, are copied
unchanged. The files in realigned/rigid/ were written this way from the ChlamyAnnotations STAR files at commit
1a1a57648219232216cc2662921dc3ea3f57bdfb.

Usage:
    python realign_picks.py original.star realigned.star [--transforms realigned/transforms_rigid.tsv]
"""

import argparse
import csv
from pathlib import Path

import numpy as np


def read_transforms(path):
    """{tomogram number: (R, t)} for the tomograms whose volume changed."""
    transforms = {}
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["volume_changed"] == "True":
                R = np.array([[float(row[f"R{i}{j}"]) for j in range(3)] for i in range(3)])
                # The table rounds R to 8 decimals. Use the nearest exact rotation: with a slightly non-orthogonal R,
                # angles of picks with a tilt near 0 or 180 degrees would come out up to 0.001 degree off.
                u, _, vt = np.linalg.svd(R)
                t = np.array([float(row[f"t{c}"]) for c in "xyz"])
                transforms[int(row["tomo"])] = (u @ vt, t)
    return transforms


def euler_to_matrix(rot, tilt, psi):
    """RELION's rotation matrix A for the Euler angles (rot, tilt, psi) in degrees (ZYZ convention)."""
    a, b, g = np.radians([rot, tilt, psi])
    ca, sa, cb, sb, cg, sg = np.cos(a), np.sin(a), np.cos(b), np.sin(b), np.cos(g), np.sin(g)
    return np.array(
        [
            [cg * cb * ca - sg * sa, cg * cb * sa + sg * ca, -cg * sb],
            [-sg * cb * ca - cg * sa, -sg * cb * sa + cg * ca, sg * sb],
            [sb * ca, sb * sa, cb],
        ]
    )


def matrix_to_euler(A):
    """The Euler angles (rot, tilt, psi) in degrees of RELION's rotation matrix A (RELION's Euler_matrix2angles)."""
    eps = np.finfo(np.float32).eps
    abs_sin_tilt = np.hypot(A[0, 2], A[1, 2])
    if abs_sin_tilt > 16 * eps:
        psi = np.arctan2(A[1, 2], -A[0, 2])
        rot = np.arctan2(A[2, 1], A[2, 0])
        if abs(np.sin(psi)) < eps:
            sign = np.sign(-A[0, 2] / np.cos(psi))
        else:
            sign = np.sign(A[1, 2]) if np.sin(psi) > 0 else -np.sign(A[1, 2])
        tilt = np.arctan2(sign * abs_sin_tilt, A[2, 2])
    elif A[2, 2] > 0:
        rot, tilt, psi = 0.0, 0.0, np.arctan2(-A[1, 0], A[0, 0])
    else:
        rot, tilt, psi = 0.0, np.pi, np.arctan2(A[1, 0], -A[0, 0])
    return np.degrees([rot, tilt, psi])


def realign(lines, transforms):
    """The lines of a STAR file with the rows of changed tomograms mapped. Returns (lines, number of rows mapped)."""
    columns, out, mapped = [], list(lines), 0
    for i, line in enumerate(lines):
        text = line.strip()
        if text.startswith("_rln"):
            columns.append(text.split()[0][1:])  # "_rlnCoordinateX #1" -> "rlnCoordinateX"
            continue
        if not text or not columns or text.startswith(("#", "data_", "loop_")):
            continue
        values = text.split()
        row = dict(zip(columns, values))
        number = int(row["rlnTomoName"].split("_")[1])  # "tomo_0433" -> 433
        if number not in transforms:
            continue
        R, t = transforms[number]
        position = R @ np.array([float(row[f"rlnCoordinate{c}"]) for c in "XYZ"]) + t
        angles = matrix_to_euler(R @ euler_to_matrix(*(float(row[f"rlnAngle{a}"]) for a in ("Rot", "Tilt", "Psi"))))
        new = dict(
            zip(
                [f"rlnCoordinate{c}" for c in "XYZ"] + ["rlnAngleRot", "rlnAngleTilt", "rlnAnglePsi"],
                [*position, *angles],
            )
        )
        out[i] = "\t".join(f"{new[c]:.6f}" if c in new else v for c, v in zip(columns, values))
        mapped += 1
    return out, mapped


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("original", help="STAR file with picks on the superseded tomograms")
    parser.add_argument("realigned", help="STAR file to write")
    here = Path(__file__).resolve().parent
    parser.add_argument(
        "--transforms",
        default=here / "realigned" / "transforms_rigid.tsv",
        help="table of rigid transforms (default: realigned/transforms_rigid.tsv next to this script)",
    )
    args = parser.parse_args()
    lines = Path(args.original).read_text().splitlines()
    out, mapped = realign(lines, read_transforms(args.transforms))
    Path(args.realigned).write_text("\n".join(out) + "\n")
    rows = sum(1 for a, b in zip(lines, out) if a != b)
    print(f"{args.realigned}: {mapped} rows mapped ({rows} changed), all other lines copied")


if __name__ == "__main__":
    main()
