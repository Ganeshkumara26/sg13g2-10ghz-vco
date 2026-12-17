#!/usr/bin/env python3
"""
vf_xfmr_sym.py: Synthesize strictly passive broadband 5-port Vector Fitting
SPICE macromodel (xfmr_x185_sym_vf2.sub) from symmetric openEMS Touchstone
data (x185_sym_5port.s5p) across 0.5-35.0 GHz.
"""
import os
import numpy as np
import skrf as rf
from skrf.vectorFitting import VectorFitting

EM_DIR = os.path.dirname(os.path.abspath(__file__))
S5P_PATH = os.path.join(EM_DIR, "x185_sym_5port.s5p")
SUB_PATH = os.path.join(EM_DIR, "xfmr_x185_sym_vf2.sub")

ntwk_full = rf.Network(S5P_PATH)
mask = ntwk_full.f <= 35.0e9
f_sub = ntwk_full.f[mask]
s_sub = ntwk_full.s[mask].copy()

# Project tiny numerical FDTD overshoot (max_sv = 1.00023) strictly inside passive cone <= 0.9990
for k in range(len(f_sub)):
    U, sig, Vh = np.linalg.svd(s_sub[k])
    sig_clamped = np.minimum(sig, 0.9990)
    s_sub[k] = U @ np.diag(sig_clamped) @ Vh

ntwk = rf.Network(frequency=rf.Frequency.from_f(f_sub, unit="Hz"), s=s_sub, z0=ntwk_full.z0[mask])

vf = VectorFitting(ntwk)
vf.vector_fit(
    n_poles_real=3,
    n_poles_cmplx=6,
    init_pole_spacing="lin",
    fit_constant=True,
    fit_proportional=False,
)
raw_rms = vf.get_rms_error()
was_p = vf.is_passive()
if not was_p:
    vf.passivity_enforce(n_samples=1000)
post_rms = vf.get_rms_error()
is_p = vf.is_passive()
print(f"(3R,6C): raw_rms={raw_rms:.5f} (passive={was_p}) -> post_rms={post_rms:.5f} (passive={is_p})")
assert is_p and post_rms < 0.005, f"Passivity/accuracy check failed: rms={post_rms}, passive={is_p}"
vf.write_spice_subcircuit_s(SUB_PATH, fitted_model_name="xfmr_x185_sym_vf2")
print(f"Exported {SUB_PATH}")
