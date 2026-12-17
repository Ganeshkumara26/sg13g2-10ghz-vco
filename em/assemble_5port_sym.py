#!/usr/bin/env python3
"""
assemble_5port_sym.py: Assemble 5-port S-parameter matrix from 3 symmetric
openEMS runs (Port 1=P+, Port 3=VDD, Port 4=S+) using exact x <-> -x mirror
symmetry (P1 <-> P2, P4 <-> P5, P3 <-> P3), saving x185_sym_5port.s5p.
"""
import sys, os
import numpy as np

def assemble_sym(tag='x185_sym', workdir='.'):
    p_map = {1: os.path.join(workdir, f'sim_{tag}_p1', f'Scol_{tag}_p1.npz'),
             3: os.path.join(workdir, f'sim_{tag}_p3', f'Scol_{tag}_p3.npz'),
             4: os.path.join(workdir, f'sim_{tag}_p4', f'Scol_{tag}_p4.npz')}
    for p, fn in p_map.items():
        if not os.path.exists(fn):
            print(f"[ASSEMBLE_SYM] Missing port {p}: {fn}")
            return None

    d1 = np.load(p_map[1]); d3 = np.load(p_map[3]); d4 = np.load(p_map[4])
    f = d1['f']; nf = len(f)
    S = np.zeros((nf, 5, 5), dtype=complex)

    # Mirror permutation: 0<->1 (P+<->P-), 2<->2 (VDD), 3<->4 (S+<->S-)
    perm = [1, 0, 2, 4, 3]
    S[:, :, 0] = d1['S'].T
    S[:, :, 2] = d3['S'].T
    S[:, :, 3] = d4['S'].T
    # Mirror columns 2 (idx 1) and 5 (idx 4)
    S[:, :, 1] = S[:, perm, 0]
    S[:, :, 4] = S[:, perm, 3]

    # Check reciprocity across simulated ports
    recip_max = 0.0
    for i in range(5):
        for j in range(i + 1, 5):
            recip_max = max(recip_max, float(np.max(np.abs(S[:, i, j] - S[:, j, i]))))
    print(f"[ASSEMBLE_SYM] Max reciprocity error = {recip_max:.4e}")

    S_sym = 0.5 * (S + np.transpose(S, (0, 2, 1)))
    asym = float(np.max(np.abs(S_sym[:, 3, 3] - S_sym[:, 4, 4])))
    print(f"[ASSEMBLE_SYM] Port S44-S55 asymmetry = {asym:.4e}")

    I5 = np.eye(5)
    pass_viol = 0
    max_sv = 0.0
    for k in range(nf):
        sv = np.linalg.svd(S_sym[k], compute_uv=False)[0]
        max_sv = max(max_sv, float(sv))
        if np.min(np.linalg.eigvalsh(I5 - np.conj(S_sym[k].T) @ S_sym[k])) < -1e-4:
            pass_viol += 1
    print(f"[ASSEMBLE_SYM] Max singular value = {max_sv:.6f}, passivity violations = {pass_viol}/{nf}")

    s5p_path = os.path.join(workdir, f'{tag}_5port.s5p')
    with open(s5p_path, 'w') as out:
        out.write(f"! 5-Port Symmetric S-parameters from OpenEMS FDTD ({tag})\n")
        out.write("# HZ S RI R 50\n")
        for k in range(nf):
            vals = " ".join(f"{S_sym[k,i,j].real:.8e} {S_sym[k,i,j].imag:.8e}"
                            for i in range(5) for j in range(5))
            out.write(f"{f[k]:.6e} {vals}\n")
    print(f"[ASSEMBLE_SYM] Saved Touchstone S5P: {s5p_path}")
    return s5p_path

if __name__ == '__main__':
    tag = sys.argv[1] if len(sys.argv) > 1 else 'x185_sym'
    assemble_sym(tag, os.path.dirname(os.path.abspath(__file__)))
