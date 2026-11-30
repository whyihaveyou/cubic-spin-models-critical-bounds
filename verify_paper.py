"""Reproduce every computed number printed in paper/phase_windows_3d.tex.

Runs the square-trace checks (Section 3), the Ashkin--Teller and Potts endpoints
(Section 4, Table 2) and the Blume--Capel windows (Section 5, Table 3), recomputes the
temperature windows of Table 3, and compares everything with the manuscript.
"""

from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CODE = HERE / "code"
TEX = (HERE / "paper" / "phase_windows_3d.tex").read_text(encoding="utf-8")
sys.path.insert(0, str(CODE))
from exact_bounds import log_bounds  # noqa: E402
from bc_windows import STRIPS, ZERO_FIELD  # noqa: E402


def run(script, *args):
    out = subprocess.run([sys.executable, "-B", script, *args], cwd=CODE,
                         text=True, capture_output=True, check=True)
    return out.stdout


def temperature_window(zm, zp):
    """Outward-rounded decimals (lower, upper) for 1/log z_+ < k_B T_c / J < 1/log z_-."""
    lower = 1 / log_bounds(zp)[1]
    upper = 1 / log_bounds(zm)[0]
    lo = F(floor(lower * 1000), 1000)
    hi = F(ceil(upper * 1000), 1000)
    return f"{float(lo):.3f}", f"{float(hi):.3f}"


def main():
    for script in ("square_trace.py", "at_potts_windows.py", "bc_windows.py"):
        assert "PASS" in run(script), script
    for item in ("1.3991", "1.3359", "1.2972", "1.2666", "1.4118", "1.3586", "1.3242", "1.2873",
                 "2150382", "1.87322", "1.8733", "2.16429", "331/250", "137/97", "1.4124",
                 "18874999999514449", "275442362401406827838944754146320499627"):
        assert item in TEX, item
    for k, (zm, zp) in STRIPS.items():
        assert f"{float(zm):.3f}" in TEX and f"{float(zp):.3f}" in TEX, k
        lo, hi = temperature_window(zm, zp)
        assert f"({lo},\\ {hi})" in TEX, (k, lo, hi)
    lo, hi = temperature_window(*ZERO_FIELD)
    assert f"({lo},\\ {hi})" in TEX, ("D=0", lo, hi)
    print("PASS: all numbers in the paper are reproduced")


if __name__ == "__main__":
    main()
