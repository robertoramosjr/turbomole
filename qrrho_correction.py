#!/usr/bin/env python3
"""
Quasi-RRHO correction to G from low-frequency modes (kcal/mol, add to RRHO G).

grimme : entropy interpolated between harmonic oscillator and free rotor,
         w = 1/(1+(w0/nu)^4), Bav = 1e-44 kg m^2 (entropy term only)
truhlar: modes below w0 have their entropy evaluated at w0
Imaginary modes and |nu| < 1 cm^-1 are ignored.

Usage:
    python3 qrrho_correction.py --vibspectrum vibspectrum [--w0 100] [--method grimme]
"""

import argparse
import math

H = 6.62607015e-34
KB = 1.380649e-23
C_CM = 2.99792458e10
R_KCAL = 8.31446261815324 / 4184.0
BAV = 1.0e-44


def _s_harmonic(nu, t):
    x = H * C_CM * nu / (KB * t)
    return R_KCAL * (x / math.expm1(x) - math.log(-math.expm1(-x)))


def _s_rotor(nu, t):
    mu = H / (8 * math.pi ** 2 * nu * C_CM)
    mu = mu * BAV / (mu + BAV)
    return R_KCAL * (0.5 + math.log(math.sqrt(8 * math.pi ** 3 * mu * KB * t / H ** 2)))


def qrrho_correction(freqs_cm, T=298.15, w0=100.0, method="grimme"):
    total = 0.0
    for nu in freqs_cm:
        if nu < 1.0:
            continue
        s = _s_harmonic(nu, T)
        if method == "grimme":
            w = 1.0 / (1.0 + (w0 / nu) ** 4)
            total += T * (1.0 - w) * (s - _s_rotor(nu, T))
        elif method == "truhlar":
            total += T * (s - _s_harmonic(max(nu, w0), T))
        else:
            raise ValueError(f"unknown method {method}")
    return total


def read_vibspectrum(path):
    freqs = []
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) >= 3 and p[0].isdigit():
                for tok in p[1:3]:
                    try:
                        freqs.append(float(tok))
                        break
                    except ValueError:
                        continue
    return freqs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vibspectrum", required=True)
    ap.add_argument("--w0", type=float, default=100.0)
    ap.add_argument("--method", choices=["grimme", "truhlar"], default="grimme")
    args = ap.parse_args()
    corr = qrrho_correction(read_vibspectrum(args.vibspectrum), w0=args.w0, method=args.method)
    print(f"{corr:.3f} kcal/mol")


if __name__ == "__main__":
    main()
