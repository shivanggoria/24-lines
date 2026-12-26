"""Test the suggested exact value against 200 digits. Needs: pip install mpmath

This is strong numerical evidence, not a proof.
"""
import json
from pathlib import Path
from mpmath import mp, mpc, mpf, nstr, sqrt

mp.dps = 210
rows = json.loads((Path(__file__).parent / "data/6x24_200_digits.json").read_text())
lines = [[mpc(mpf(a), mpf(b)) for a, b in row] for row in rows]
size = [sum(abs(x) ** 2 for x in line) for line in lines]
squares = [abs(sum(a.conjugate() * b for a, b in zip(lines[i], lines[j]))) ** 2 / (size[i] * size[j])
           for i in range(24) for j in range(i)]
z = 1 / squares[0]
print("pairs                         ", len(squares))
print("largest minus smallest square ", nstr(max(squares) - min(squares), 3))
print("coherence                     ", nstr(sqrt(squares[0]), 40))
print("z = 1/coherence^2             ", nstr(z, 40))
print("z^3 - 16z^2 + 83z - 144       ", nstr(z**3 - 16 * z**2 + 83 * z - 144, 3))
