#!/usr/bin/env python3
"""
Marcus estimate for outer-sphere electron transfer (kcal/mol).

lambda_inner_4pt is the Nelsen four-point sum for ONE redox couple
(self-exchange); for a cross reaction use (lambda_D + lambda_A)/2.

Usage:
    python3 marcus_et.py --dG0 -10 --lam-in 15 --a1 3 --a2 3 --R 6
"""

import argparse

HARTREE_KCAL = 627.5095
COULOMB_KCAL_A = 332.0637


def lambda_inner_4pt(e_D_D, e_D_Dp, e_Dp_Dp, e_Dp_D):
    """e_X_Y = energy (Hartree) of state X at the geometry of state Y."""
    return ((e_D_Dp - e_D_D) + (e_Dp_D - e_Dp_Dp)) * HARTREE_KCAL


def lambda_outer(a1_A, a2_A, R_A, n=1.3334, eps=80.10):
    """Two-sphere solvent reorganization energy, one electron transferred."""
    return COULOMB_KCAL_A * (0.5 / a1_A + 0.5 / a2_A - 1.0 / R_A) * (1 / n ** 2 - 1 / eps)


def marcus_barrier(dG0, lam):
    return (lam + dG0) ** 2 / (4.0 * lam)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dG0", type=float, required=True)
    ap.add_argument("--lam-in", type=float, required=True)
    ap.add_argument("--a1", type=float, required=True)
    ap.add_argument("--a2", type=float, required=True)
    ap.add_argument("--R", type=float, required=True)
    args = ap.parse_args()
    lam = args.lam_in + lambda_outer(args.a1, args.a2, args.R)
    print(f"lambda = {lam:.2f}; dG_act = {marcus_barrier(args.dG0, lam):.2f} kcal/mol")


if __name__ == "__main__":
    main()
