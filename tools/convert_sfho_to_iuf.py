#!/usr/bin/env python3
"""
Convert SFHo Hempel EOS data to iuf-compatible Fortran unformatted binary.

Combines:
  - shen98format (ASCII, no electrons) → thermodynamics
  - bin format (Fortran unformatted, with electrons) → individual compositions (Xd, Xt, X3He, Xa)

Output: iuf-compatible binary with shape (81, 60, 326, 21)
  Matching the format expected by EOSmaker's read_table_Hempel_sc_iuf.F90

Usage: python3 convert_sfho_to_iuf.py
"""

import numpy as np
from scipy.io import FortranFile
import os

# Paths
SHEN98_PATH = os.path.expanduser(
    "~/data/eos-tables-hempel/sfho_frdm_shen98format/sfho_frdm_eos_shen98format_v1.03.tab"
)
BIN_PATH = os.path.expanduser(
    "~/data/eos-tables-hempel/sfho_frdm_bin/sfho_frdm_eos_v1.03.bin"
)
X4LI_PATH = os.path.expanduser(
    "~/data/eos-tables-hempel/sfho_frdm_comp/x4li_grid.bin"
)
OUTPUT_PATH = os.path.expanduser(
    "~/data/eos-tables-hempel/sfho_frdm_iuf_converted.bin"
)

# Grid dimensions
NT = 81    # temperature points
NY = 60    # ye points (1-60, skip ye=0 from bin)
NB = 326       # density points (full grid; k=308-325 filled with boundary values)
NVARS_IUF = 21  # iuf output variables

# ==== Read shen98format (ASCII, no electrons) ====
print("Reading shen98format...")
# shape: (NT, NY, NB, 19 cols)
shen98 = np.zeros((NT, NY, NB, 19), dtype=np.float64)

with open(SHEN98_PATH, 'r') as f:
    for i in range(NT):  # temperature loop
        f.readline()  # comment line "cccc..."
        line = f.readline()  # "  Temperature=  X.XXXXXXE-XX"
        temp = float(line.split('=')[1])
        f.readline()  # blank line
        for j in range(NY):  # ye loop
            for k in range(NB):  # nb loop
                vals = list(map(float, f.readline().split()))
                assert len(vals) == 19, f"Expected 19 cols, got {len(vals)} at i={i},j={j},k={k}"
                shen98[i, j, k, :] = vals
            f.readline()  # blank line between ye blocks

# Fill k=308-325 (zero data) with boundary values from k=307
NB_VALID = 308
for k in range(NB_VALID, NB):
    shen98[:, :, k, :] = shen98[:, :, NB_VALID - 1, :]

print(f"  shen98 shape: {shen98.shape}")
print(f"  T range: [{shen98[0,0,0,0]:.6e}, {shen98[-1,0,0,0]:.6e}] (col 0 = logrho)")

# Shen98 column mapping (0-indexed):
# 0: log(rho), 1: nb, 2: log(yp), 3: yp
# 4: f/nb-938, 5: e/nb-amu, 6: s/nb
# 7: <A>, 8: <Z>, 9: m*
# 10: Xn, 11: Xp, 12: Xs(light), 13: XA(heavy)
# 14: p [MeV/fm^3], 15: mu_n-m_n, 16: mu_p-m_p
# 17: <a>(light A), 18: <z>(light Z)

# ==== Read bin format (Fortran unformatted, with electrons) ====
print("Reading bin format...")
# bin shape: (NT, NY+1, NB, 18) with ye index 0..60
ff = FortranFile(BIN_PATH, 'r')
bin_data = ff.read_reals(dtype=np.float64)
ff.close()

# Reshape: Fortran order is (T, Y, NB, entries) with Y=0..60
bin_data = bin_data.reshape((NT, NY + 1, NB, 18), order='F')
print(f"  bin shape: {bin_data.shape}")

# Skip ye=0 → take ye indices 1..60
bin_ye = bin_data[:, 1:, :, :]  # (81, 60, 326, 18)

# Fill k=308-325 with boundary values from k=307
for k in range(NB_VALID, NB):
    bin_ye[:, :, k, :] = bin_ye[:, :, NB_VALID - 1, :]

# ==== Read X4Li from composition module extraction ====
print("Reading X4Li from composition module...")
with open(X4LI_PATH, 'rb') as f:
    import struct
    rec_size = struct.unpack('=i', f.read(4))[0]
    x4li_data = np.frombuffer(f.read(rec_size), dtype=np.float64).copy()
    x4li_data = x4li_data.reshape((81, 60, NB), order='F')
print(f"  X4Li shape: {x4li_data.shape}, range: [{x4li_data.min():.4e}, {x4li_data.max():.4e}]")
# Fill boundary
for k in range(NB_VALID, NB):
    x4li_data[:, :, k] = x4li_data[:, :, NB_VALID - 1]
print(f"  bin (ye>0) shape: {bin_ye.shape}")

# Bin column mapping (0-indexed):
# 0: nb, 1: yp
# 2: e/nb, 3: p, 4: s/nb
# 5: mu_n-m_n, 6: mu_p-m_p, 7: mu_e-m_e
# 8: f/nb, 9: Xn, 10: Xp
# 11: Xd, 12: Xt, 13: Xh(3He), 14: Xa(alpha)
# 15: XA(heavy), 16: <A>, 17: <Z>

# ==== Verify grids match ====
# Check a few values
print("\nGrid consistency checks:")
# logrho from shen98 vs computed from bin
for k_idx in [0, 100, 307]:
    s_logrho = shen98[0, 0, k_idx, 0]
    b_nb = bin_ye[0, 0, k_idx, 0]  # nb in fm^-3
    b_logrho = np.log10(b_nb * 1.66053928e-24 * 1e39)  # convert to g/cm^3
    print(f"  k={k_idx}: shen98 logrho={s_logrho:.6f}, bin logrho={b_logrho:.6f}, diff={abs(s_logrho-b_logrho):.2e}")

# Check Xn matches between formats (should be identical nuclear physics)
print("\nComposition consistency (Xn):")
for (i,j,k) in [(0,0,0), (40,30,163), (80,59,307)]:
    s_xn = shen98[i, j, k, 10]
    b_xn = bin_ye[i, j, k, 9]
    print(f"  ({i},{j},{k}): shen98={s_xn:.6e}, bin={b_xn:.6e}, diff={abs(s_xn-b_xn):.2e}")

# Check alpha vs Xs
print("\nXa (bin) vs Xs (shen98) at a few points:")
for (i,j,k) in [(40,30,163), (20,10,200)]:
    s_xs = shen98[i, j, k, 12]  # Xs = all light nuclei
    b_xa = bin_ye[i, j, k, 14]  # Xa = alpha only
    b_xd = bin_ye[i, j, k, 11]
    b_xt = bin_ye[i, j, k, 12]
    b_x3he = bin_ye[i, j, k, 13]
    b_light_sum = b_xa + b_xd + b_xt + b_x3he
    print(f"  ({i},{j},{k}): shen98 Xs={s_xs:.6e}, bin Xa={b_xa:.6e}, bin light_sum={b_light_sum:.6e}")

# ==== Build iuf-format array ====
print("\nBuilding iuf-format array...")
# iuf layout uses Fortran 1-indexed column numbers from eos_table_Hempel_sc_iuf.F90.
# Python 0-indexed = Fortran index - 1.
# Fortran indices 1-4 are grid data (logrho, nb, logyp, yp) — not used but must be present.
# Fortran indices 5-21 are physics data:
#   F5  (P4):  ifree    = f/nb-938 [MeV]      ← shen98 col 4
#   F6  (P5):  ienergy  = e/nb-amu [MeV]      ← shen98 col 5
#   F7  (P6):  ientropy = s/nb [kB]           ← shen98 col 6
#   F8  (P7):  iabar    = <A>                 ← shen98 col 7
#   F9  (P8):  izbar    = <Z>                 ← shen98 col 8
#   F10 (P9):  imasseff = m*                  ← shen98 col 9
#   F11 (P10): ixn      = Xn                  ← bin col 9
#   F12 (P11): ixp      = Xp                  ← bin col 10
#   F13 (P12): ixa      = Xa (alpha)          ← bin col 14
#   F14 (P13): ixh      = XA (heavy)          ← bin col 15
#   F15 (P14): ipress   = p [MeV/fm^3]       ← shen98 col 14
#   F16 (P15): imun     = mu_n-m_n            ← shen98 col 15
#   F17 (P16): imup     = mu_p-m_p            ← shen98 col 16
#   F18 (P17): ixd      = Xd                  ← bin col 11
#   F19 (P18): ixt      = Xt                  ← bin col 12
#   F20 (P19): ix3he    = X3He                ← bin col 13
#   F21 (P20): ix4li    = X4Li                ← 0.0 (not in v1.03)

iuf = np.zeros((NT, NY, NB, NVARS_IUF), dtype=np.float64, order='F')

# Grid data (indices 0-3 in Python = Fortran 1-4)
# Not used by EOSmaker (it recomputes grids), but fill for completeness
iuf[:,:,:, 0] = shen98[:,:,:, 0]   # logrho
iuf[:,:,:, 1] = shen98[:,:,:, 1]   # nb
iuf[:,:,:, 2] = shen98[:,:,:, 2]   # logyp
iuf[:,:,:, 3] = shen98[:,:,:, 3]   # yp

# Thermodynamics from shen98 (no electrons)
iuf[:,:,:, 4] = shen98[:,:,:, 4]   # f/nb-938
iuf[:,:,:, 5] = shen98[:,:,:, 5]   # e/nb-amu
iuf[:,:,:, 6] = shen98[:,:,:, 6]   # s/nb
iuf[:,:,:, 7] = shen98[:,:,:, 7]   # <A>
iuf[:,:,:, 8] = shen98[:,:,:, 8]   # <Z>
iuf[:,:,:, 9] = shen98[:,:,:, 9]   # m*
iuf[:,:,:,14] = shen98[:,:,:,14]   # pressure
iuf[:,:,:,15] = shen98[:,:,:,15]   # mu_n
iuf[:,:,:,16] = shen98[:,:,:,16]   # mu_p

# Compositions from bin (individual light nuclei)
iuf[:,:,:,10] = bin_ye[:,:,:, 9]   # Xn
iuf[:,:,:,11] = bin_ye[:,:,:,10]   # Xp
iuf[:,:,:,12] = bin_ye[:,:,:,14]   # Xa (alpha)
iuf[:,:,:,13] = bin_ye[:,:,:,15] - x4li_data  # XA (heavy), subtract X4Li which was lumped in
iuf[:,:,:,13] = np.maximum(iuf[:,:,:,13], 0.0)  # Ensure non-negative
iuf[:,:,:,17] = bin_ye[:,:,:,11]   # Xd
iuf[:,:,:,18] = bin_ye[:,:,:,12]   # Xt
iuf[:,:,:,19] = bin_ye[:,:,:,13]   # X3He
iuf[:,:,:,20] = x4li_data           # X4Li from composition module

# Verify mass fraction conservation
print("\nMass fraction conservation check:")
xsum = iuf[:,:,:,10] + iuf[:,:,:,11] + iuf[:,:,:,12] + iuf[:,:,:,13] + \
       iuf[:,:,:,17] + iuf[:,:,:,18] + iuf[:,:,:,19] + iuf[:,:,:,20]
print(f"  Xn+Xp+Xa+Xh+Xd+Xt+X3He+X4Li: min={xsum.min():.10f}, max={xsum.max():.10f}")
print(f"  |1-sum| max: {np.abs(1.0 - xsum).max():.6e}")

# ==== Write Fortran unformatted binary ====
print(f"\nWriting iuf-compatible binary to {OUTPUT_PATH}...")
# Must write in Fortran column-major order with record markers
# scipy's FortranFile.write_record uses tobytes() which defaults to C-order!
import struct
data_bytes = iuf.tobytes(order='F')  # Force Fortran memory order
record_size = len(data_bytes)
with open(OUTPUT_PATH, 'wb') as f:
    f.write(struct.pack('=i', record_size))  # 4-byte record header
    f.write(data_bytes)
    f.write(struct.pack('=i', record_size))  # 4-byte record footer

filesize = os.path.getsize(OUTPUT_PATH)
expected = NT * NY * NB * NVARS_IUF * 8  # 8 bytes per float64
print(f"  File size: {filesize:,} bytes (data: {expected:,} bytes + record markers)")
print("Done!")
