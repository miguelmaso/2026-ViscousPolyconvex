"""
Time-temperature superposition (TTS) of the Liao et al. (2020) cyclic tests onto
the reference temperature T0 = 293.15 K.

Each test measured at temperature T and stretch rate v is mapped to an equivalent
test at T0 with

    rate_ref   = a_T * v                (horizontal shift, reduced rate)
    stress_ref = b_T * stress,  b_T = T0 / T   (entropic vertical shift)

The shift factor follows the WLF equation written about the glass transition,

    log10 a(T) = -C1g (T - Tg) / (C2g + T - Tg),      a_T = a(T) / a(T0),

with the "universal" constants C1g = 17.44, C2g = 51.6 K. Tg is used as an effective
WLF parameter: Tg = 215.59 K (-57.6 °C) gives a_T(0 °C) = 18.9, the value obtained by
fitting a_T jointly with the 3 Maxwell branches of Calibration.jl to these data
(the DSC value Tg = -40 °C, Sheng et al. 2012, gives a_T = 58 and a clearly worse fit).
Tests below T0 become equivalent faster tests: the 0 °C data (0.03-0.1 1/s) maps to
roughly 0.57-1.9 1/s at 20 °C.

Usage (no third-party packages needed):

    python3 tts_shift.py                      # 20 °C + 0 °C, every curve
    python3 tts_shift.py --max-stretch 2      # same, cut at lambda <= 2
    python3 tts_shift.py --tg 233.15 -o out.csv   # DSC Tg, a_T(0 °C) = 58
"""

import argparse
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

T0 = 293.15     # Reference temperature [K]
TG = 215.59     # Effective WLF Tg [K]: a_T(0 °C) = 18.9 fitted with the branches (DSC: 233.15 K)
C1G = 17.44     # Universal WLF constants about Tg
C2G = 51.6      # [K]

# Curves at the reference temperature, same selection as cyclic-loading-293.csv
# (ids 128-130 are the lambda = 9 tests, excluded there as well).
EXCLUDED_IDS = {"128", "129", "130"}


def log10_a(T, tg=TG, c1=C1G, c2=C2G):
  return -c1 * (T - tg) / (c2 + T - tg)


def shift_factor(T, tg=TG, c1=C1G, c2=C2G, t0=T0):
  """a_T such that rate_ref = a_T * rate."""
  return 10.0 ** (log10_a(T, tg, c1, c2) - log10_a(t0, tg, c1, c2))


def read_tests(path):
  tests = {}
  with open(path, encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
      key = r["id"]
      t = tests.setdefault(key, {"id": key, "temp": float(r["temp"]), "rate": float(r["rate"]), "pts": []})
      t["pts"].append((float(r["stretch"]), float(r["stress"])))
  return list(tests.values())


def cut_at_stretch(pts, lmax, tol=0.05):
  """Keep whole curves that peak below lmax; otherwise keep only the measured loading points up to lmax.

  No interpolated end point is added: HyperCalibration derives a constant time step from the mean
  stretch increment of the loading branch, so a short last increment would distort it.
  """
  i_peak = max(range(len(pts)), key=lambda i: pts[i][0])
  if pts[i_peak][0] <= lmax + tol:
    return pts
  return [p for p in pts[:i_peak + 1] if p[0] <= lmax + tol]


def main():
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument("-i", "--input", default=os.path.join(HERE, "cyclic-loading.csv"))
  ap.add_argument("-o", "--output", default=None)
  ap.add_argument("--temps", type=float, nargs="+", default=[273.15, 293.15], help="temperatures to include [K]")
  ap.add_argument("--tg", type=float, default=TG, help="glass transition temperature [K]")
  ap.add_argument("--max-stretch", type=float, default=None, help="cut loading branches at this stretch")
  args = ap.parse_args()

  if args.output is None:
    suffix = "" if args.max_stretch is None else f"-lambda{args.max_stretch:g}"
    args.output = os.path.join(HERE, f"cyclic-loading-tts-{T0:.0f}{suffix}.csv")

  tests = [t for t in read_tests(args.input)
           if any(abs(t["temp"] - T) < 0.5 for T in args.temps) and t["id"] not in EXCLUDED_IDS]
  tests.sort(key=lambda t: (-t["temp"], t["rate"], int(t["id"])))

  print(f"WLF: Tg = {args.tg:.2f} K, C1g = {C1G}, C2g = {C2G} K, T0 = {T0} K")
  print(f"{'id':>4} {'T [K]':>7} {'rate':>6} {'a_T':>9} {'b_T':>6} {'rate_ref':>9} {'λmax':>5} {'n':>4} {'Δλ min/max':>11}")
  with open(args.output, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["id", "temp", "rate", "stretch", "stress", "temp_exp", "rate_exp", "aT", "bT"])
    for t in tests:
      aT = shift_factor(t["temp"], tg=args.tg)
      bT = T0 / t["temp"]
      pts = t["pts"] if args.max_stretch is None else cut_at_stretch(t["pts"], args.max_stretch)
      vref = aT * t["rate"]
      for lam, s in pts:
        w.writerow([t["id"], f"{T0:.2f}", f"{vref:.6g}", f"{lam:.9g}", f"{bT * s:.9g}",
                    f"{t['temp']:.2f}", f"{t['rate']:g}", f"{aT:.6g}", f"{bT:.6f}"])
      ip = max(range(len(pts)), key=lambda i: pts[i][0])
      dl = [pts[i + 1][0] - pts[i][0] for i in range(ip)]
      print(f"{t['id']:>4} {t['temp']:7.2f} {t['rate']:6.2f} {aT:9.3g} {bT:6.3f} {vref:9.3g} "
            f"{pts[ip][0]:5.2f} {len(pts):4d} {min(dl):5.3f}/{max(dl):5.3f}")
  print(f"Written {os.path.relpath(args.output, HERE)}")


if __name__ == "__main__":
  main()
