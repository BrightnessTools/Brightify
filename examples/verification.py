#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
from pathlib import Path

if "--help" in sys.argv or "-h" in sys.argv or len(sys.argv) > 9:
    print("This script verifies parts of brightify by filtering data and making calculations with a Flat model and plotting the results.")
    print("Usage: python verification.py [mcpl_file_path] [primary_protons] [pCurrent] [pos_size_x] [pos_size_y] [dir_size] [min_energy] [max_energy]")
    print("Default values will be used if arguments are not provided, or if they are set to 0 (zero).")
    print("mcpl_file_path: Path to the MCPL file (default: examples/uniform/output.mcpl.gz)")
    print("primary_protons: Number of primary protons (default: 47000000)")
    print("pCurrent: Proton current in A (default: 1.0)")
    print("pos_size_x: Position size in x-direction in cm (default: 1.0)")
    print("pos_size_y: Position size in y-direction in cm (default: 1.0)")
    print("dir_size: Direction size in radians (default: 6e-3)")
    print("min_energy: Minimum energy in MeV for filtering neutrons (default: 0.0)")
    print("max_energy: Maximum energy in MeV for filtering neutrons (default: 2.0)")
    exit(0)

mcpl_file_path = Path(__file__).parent / "uniform" / "output.mcpl.gz" if (len(sys.argv) < 2 or str(sys.argv[1]) == "0") else Path(sys.argv[1])
primary_protons = 47000000 if (len(sys.argv) < 3 or str(sys.argv[2]) == "0") else int(sys.argv[2])
pCurrent = 1.0 if (len(sys.argv) < 4 or str(sys.argv[3]) == "0") else float(sys.argv[3])
pos_size_x = 1.0 if (len(sys.argv) < 5 or str(sys.argv[4]) == "0") else float(sys.argv[4])
pos_size_y = 1.0 if (len(sys.argv) < 6 or str(sys.argv[5]) == "0") else float(sys.argv[5])
dir_size = 6e-3 if (len(sys.argv) < 7 or str(sys.argv[6]) == "0") else float(sys.argv[6])
min_energy = 0.0 if (len(sys.argv) < 8 or str(sys.argv[7]) == "0") else float(sys.argv[7])
max_energy = 2.0 if (len(sys.argv) < 9 or str(sys.argv[8]) == "0") else float(sys.argv[8])

print(f"Using MCPL file: {mcpl_file_path}")
print("Parameters:")
print(f"  primary_protons: {primary_protons}")
print(f"  pCurrent: {pCurrent}")
print(f"  pos_size_x: {pos_size_x}")
print(f"  pos_size_y: {pos_size_y}")
print(f"  dir_size: {dir_size}")
print(f"  min_energy: {min_energy}")
print(f"  max_energy: {max_energy}")

from brightify_mcpl import Flat
import matplotlib.pyplot as plt

flatModel = Flat(
    inputFile= mcpl_file_path,
    primary_protons = primary_protons,
    pCurrent = pCurrent,
    pos_size_x = pos_size_x,
    pos_size_y = pos_size_y,
    dir_size = dir_size
    )

flatModel.apply_filter(
    particle = 'neutron',
    energy = (min_energy, max_energy),
    )

flatModel.calculate("mean")

fig1, ax1 = flatModel.plot_brightness_map("mean")

fig2, ax2 = flatModel.plot_error_map("mean")

plt.show()