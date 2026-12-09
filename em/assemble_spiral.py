#!/usr/bin/env python3
"""
assemble_spiral.py: Process 2-port OpenEMS FDTD extraction of tail spiral inductor
and generate Touchstone S2P and SPICE subcircuit spiral_tail.sub.
"""

import sys, os
import numpy as np

def assemble_spiral(tag='tail_spiral', workdir='.'):
    f1 = os.path.join(workdir, f'sim_{tag}_p1', f'Scol_{tag}_p1.npz')
    f2 = os.path.join(workdir, f'sim_{tag}_p2', f'Scol_{tag}_p2.npz')

    if not (os.path.exists(f1) and os.path.exists(f2)):
        print(f"[ASSEMBLE_SPIRAL] Missing simulation outputs ({f1} or {f2})")
        return None

    d1 = np.load(f1); d2 = np.load(f2)
    f = d1['f']
    nf = len(f)
    S = np.zeros((nf, 2, 2), dtype=complex)
    S[:, 0, 0] = d1['S'][0]
    S[:, 1, 0] = d1['S'][1]
    S[:, 0, 1] = d2['S'][0]
    S[:, 1, 1] = d2['S'][1]

    # Reciprocity enforcement
    S_sym = 0.5 * (S + np.transpose(S, (0, 2, 1)))
    recip_err = np.max(np.abs(S[:, 0, 1] - S[:, 1, 0]))
    print(f"[ASSEMBLE_SPIRAL] Max reciprocity error: {recip_err:.3e}")

    # Z-parameters
    I2 = np.eye(2)
    Z = np.zeros_like(S_sym)
    for k in range(nf):
        Z[k] = 50.0 * (I2 + S_sym[k]) @ np.linalg.inv(I2 - S_sym[k])

    w = 2.0 * np.pi * f
    # Series 2-terminal impedance (differential across spiral)
    Z_diff = Z[:, 0, 0] + Z[:, 1, 1] - Z[:, 0, 1] - Z[:, 1, 0]
    L_series = np.imag(Z_diff) / w
    R_series = np.real(Z_diff)
    Q_series = np.imag(Z_diff) / np.maximum(R_series, 1e-6)

    # Substrate capacitance approximation from Im(Y11) at low freq
    Y = np.zeros_like(Z)
    for k in range(nf):
        Y[k] = np.linalg.inv(Z[k])
    C_sub1 = np.imag(Y[:, 0, 0] + Y[:, 0, 1]) / w

    print("\n" + "="*70)
    print(" EXTRACTED TAIL SPIRAL INDUCTOR PARAMETERS")
    print("="*70)
    print("Freq (GHz) | L_series (pH) | R_series (Ω) |    Q   | C_sub (fF)")
    print("-"*70)
    for target_f in [5.0, 10.0, 15.0, 20.0, 20.5, 25.0, 30.0]:
        idx = np.argmin(np.abs(f - target_f * 1e9))
        print(f" {f[idx]/1e9:9.2f} | {L_series[idx]*1e12:13.1f} | {R_series[idx]:12.2f} | {Q_series[idx]:6.1f} | {C_sub1[idx]*1e15:10.1f}")
    print("="*70)

    idx20 = np.argmin(np.abs(f - 20.5e9))
    L_eval = L_series[idx20]
    R_eval = R_series[idx20]
    C_eval = max(C_sub1[idx20], 5e-15)

    print(f"\n[20.5 GHz Class-F2 Harmonic Operating Point]:")
    print(f"  L_tail = {L_eval*1e12:.1f} pH")
    print(f"  R_tail = {R_eval:.2f} Ω")
    print(f"  Q_tail = {Q_series[idx20]:.1f}")

    # Generate SPICE subcircuit
    sub_path = os.path.join(workdir, f'{tag}.sub')
    with open(sub_path, 'w') as out:
        out.write(f"* OpenEMS 3D FDTD Extracted Tail Spiral Inductor ({tag})\n")
        out.write(f"* Evaluated at 20.5 GHz (2*f0 harmonic)\n")
        out.write(f".subckt {tag} n1 n2 gnd\n")
        out.write(f"L1 n1 int {L_eval:.6e}\n")
        out.write(f"R1 int n2 {R_eval:.4f}\n")
        out.write(f"Csub1 n1 gnd {C_eval:.6e}\n")
        out.write(f"Csub2 n2 gnd {C_eval:.6e}\n")
        out.write(f".ends {tag}\n")
    print(f"[ASSEMBLE_SPIRAL] Saved SPICE subcircuit: {sub_path}")

    # Save S2P Touchstone
    s2p_path = os.path.join(workdir, f'{tag}.s2p')
    with open(s2p_path, 'w') as out:
        out.write("! 2-Port S-parameters from OpenEMS FDTD\n")
        out.write("# HZ S RI R 50\n")
        for k in range(nf):
            out.write(f"{f[k]:.6e} {S_sym[k,0,0].real:.8e} {S_sym[k,0,0].imag:.8e} {S_sym[k,1,0].real:.8e} {S_sym[k,1,0].imag:.8e} {S_sym[k,0,1].real:.8e} {S_sym[k,0,1].imag:.8e} {S_sym[k,1,1].real:.8e} {S_sym[k,1,1].imag:.8e}\n")
    print(f"[ASSEMBLE_SPIRAL] Saved Touchstone S2P: {s2p_path}")

    return dict(L=L_eval, R=R_eval, Q=Q_series[idx20], sub_path=sub_path)

if __name__ == '__main__':
    tag = sys.argv[1] if len(sys.argv) > 1 else 'tail_spiral'
    assemble_spiral(tag)
