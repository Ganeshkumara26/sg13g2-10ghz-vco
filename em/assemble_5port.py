#!/usr/bin/env python3
"""
assemble_5port.py: Assemble 5-port OpenEMS FDTD extraction (xfmr6.py)
and extract both differential and half-coil transformer parameters,
reciprocity/passivity, Touchstone S5P, and SPICE subcircuit.
"""

import sys, os, glob
import numpy as np

def assemble(tag='x185', workdir='.'):
    sim_dirs = [os.path.join(workdir, f'sim_{tag}_p{p}') for p in range(1, 6)]
    scol_files = [os.path.join(d, f'Scol_{tag}_p{p}.npz') for p, d in enumerate(sim_dirs, 1)]
    
    missing = [f for f in scol_files if not os.path.exists(f)]
    if missing:
        print(f"[ASSEMBLE] Missing files ({len(missing)}/5):")
        for m in missing:
            print(f"  - {m}")
        return None

    cols = []
    f = None
    for p, fn in enumerate(scol_files, 1):
        d = np.load(fn)
        if f is None:
            f = d['f']
        cols.append(d['S']) # shape (5, nf)

    nf = len(f)
    S = np.zeros((nf, 5, 5), dtype=complex)
    for p in range(5):
        S[:, :, p] = cols[p].T

    print(f"[ASSEMBLE] Assembled 5x5 S-matrix across {nf} frequency points ({f[0]/1e9:.2f} to {f[-1]/1e9:.2f} GHz)")

    # 1. Reciprocity check
    recip_max = 0.0
    for i in range(5):
        for j in range(i+1, 5):
            err = np.max(np.abs(S[:, i, j] - S[:, j, i]))
            if err > recip_max:
                recip_max = err
    print(f"[ASSEMBLE] Reciprocity max |S_ij - S_ji| = {recip_max:.4e}")

    # Enforce exact physical reciprocity
    S_sym = 0.5 * (S + np.transpose(S, (0, 2, 1)))

    # 2. Passivity check (eigenvalues of I - S^H S >= 0)
    I5 = np.eye(5)
    passivity_viol = 0
    for k in range(nf):
        Sk = S_sym[k]
        mat = I5 - np.conj(Sk.T) @ Sk
        eigvals = np.linalg.eigvalsh(mat)
        if np.min(eigvals) < -1e-4:
            passivity_viol += 1
    print(f"[ASSEMBLE] Passivity check: {passivity_viol}/{nf} points have minor passivity violation")

    # 3. Z-parameters: Z = 50 * (I + S) @ (I - S)^-1
    Z = np.zeros_like(S_sym)
    for k in range(nf):
        Z[k] = 50.0 * (I5 + S_sym[k]) @ np.linalg.inv(I5 - S_sym[k])

    w = 2.0 * np.pi * f
    # Ports: 1:P+, 2:P-, 3:VDD(pri CT), 4:S+, 5:S-(sec CT is gnd)
    # Differential primary: ports 1 & 2
    Z_pri_diff = Z[:, 0, 0] + Z[:, 1, 1] - Z[:, 0, 1] - Z[:, 1, 0]
    # Differential secondary: ports 4 & 5
    Z_sec_diff = Z[:, 3, 3] + Z[:, 4, 4] - Z[:, 3, 4] - Z[:, 4, 3]
    # Differential mutual
    Z_mut_diff = Z[:, 3, 0] - Z[:, 3, 1] - Z[:, 4, 0] + Z[:, 4, 1]

    L1 = np.imag(Z_pri_diff) / w
    L2 = np.imag(Z_sec_diff) / w
    M  = np.imag(Z_mut_diff) / w
    k_mag = M / np.sqrt(np.maximum(L1 * L2, 1e-30))
    Q1 = np.imag(Z_pri_diff) / np.maximum(np.real(Z_pri_diff), 1e-12)
    Q2 = np.imag(Z_sec_diff) / np.maximum(np.real(Z_sec_diff), 1e-12)
    R1 = np.real(Z_pri_diff)
    R2 = np.real(Z_sec_diff)

    # Half coil parameters
    # Lpp: port 1 to CT(port 3)
    Z_pp = Z[:, 0, 0] + Z[:, 2, 2] - Z[:, 0, 2] - Z[:, 2, 0]
    Lpp = np.imag(Z_pp) / w
    Rpp = np.real(Z_pp)
    # Lpn: port 2 to CT(port 3)
    Z_pn = Z[:, 1, 1] + Z[:, 2, 2] - Z[:, 1, 2] - Z[:, 2, 1]
    Lpn = np.imag(Z_pn) / w
    Rpn = np.real(Z_pn)
    # Lsp: port 4 to ground
    Z_sp = Z[:, 3, 3]
    Lsp = np.imag(Z_sp) / w
    Rsp = np.real(Z_sp)
    # Lsn: port 5 to ground
    Z_sn = Z[:, 4, 4]
    Lsn = np.imag(Z_sn) / w
    Rsn = np.real(Z_sn)

    print("\n" + "="*75)
    print(f" EXTRACTED TRANSFORMER PARAMETERS ({tag})")
    print("="*75)
    print("Freq (GHz) | L_pri (pH) | L_sec (pH) |    k    | Q_pri | Q_sec | R_pri (Ω) | R_sec (Ω)")
    print("-"*75)
    for target_f in [6.0, 8.0, 10.0, 10.25, 10.5, 12.0, 15.0]:
        idx = np.argmin(np.abs(f - target_f * 1e9))
        print(f" {f[idx]/1e9:9.2f} | {L1[idx]*1e12:10.1f} | {L2[idx]*1e12:10.1f} | {k_mag[idx]:7.3f} | {Q1[idx]:5.1f} | {Q2[idx]:5.1f} | {R1[idx]:9.2f} | {R2[idx]:9.2f}")
    print("="*75)

    # Exact 4-branch transformation matrix C:
    # Port currents i_port = C @ i_branch
    # Branch 1: outp to vdd (i1 = i_b1, i3 = -i_b1)
    # Branch 2: outn to vdd (i2 = i_b2, i3 = -i_b2)
    # Branch 3: secp to gnd (i4 = i_b3)
    # Branch 4: secn to gnd (i5 = i_b4)
    C = np.array([
        [ 1,  0,  0,  0],
        [ 0,  1,  0,  0],
        [-1, -1,  0,  0],
        [ 0,  0,  1,  0],
        [ 0,  0,  0,  1]
    ], dtype=float)

    Z_branch = np.zeros((nf, 4, 4), dtype=complex)
    for k in range(nf):
        Z_branch[k] = C.T @ Z[k] @ C

    L_br = np.imag(Z_branch) / w[:, None, None]
    R_br = np.real(Z_branch)

    idx10 = np.argmin(np.abs(f - 10.25e9))
    L_mat = L_br[idx10]
    R_mat = R_br[idx10]

    # Enforce positive semidefiniteness on branch inductance matrix
    eigvals, eigvecs = np.linalg.eigh(L_mat)
    print(f"\n[BRANCH INDUCTANCE] Eigenvalues at 10.25 GHz (pH): {eigvals * 1e12}")
    if np.min(eigvals) < 0:
        print("  Projecting L_branch onto positive semidefinite cone...")
        eigvals = np.maximum(eigvals, 1e-13)
        L_mat = eigvecs @ np.diag(eigvals) @ eigvecs.T

    L_diag = np.diag(L_mat)
    R_diag = np.diag(R_mat)
    K_mat = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            K_mat[i, j] = L_mat[i, j] / np.sqrt(L_diag[i] * L_diag[j])

    print(f"\n[10.25 GHz Details]:")
    print(f"  L_pri_diff = {L1[idx10]*1e12:.1f} pH, L_sec_diff = {L2[idx10]*1e12:.1f} pH, k_diff = {k_mag[idx10]:.3f}")
    print(f"  Branch L (pH): Lpp={L_diag[0]*1e12:.1f}, Lpn={L_diag[1]*1e12:.1f}, Lsp={L_diag[2]*1e12:.1f}, Lsn={L_diag[3]*1e12:.1f}")
    print(f"  Branch R (Ω) : Rpp={R_diag[0]:.2f}, Rpn={R_diag[1]:.2f}, Rsp={R_diag[2]:.2f}, Rsn={R_diag[3]:.2f}")
    print(f"  Couplings    : K12(pri)={K_mat[0,1]:.3f}, K34(sec)={K_mat[2,3]:.3f}")
    print(f"                 K13(pp_sp)={K_mat[0,2]:.3f}, K24(pn_sn)={K_mat[1,3]:.3f}")
    print(f"                 K14(pp_sn)={K_mat[0,3]:.3f}, K23(pn_sp)={K_mat[1,2]:.3f}")

    # Save S5P Touchstone
    s5p_path = os.path.join(workdir, f'{tag}_5port.s5p')
    write_touchstone_5port(s5p_path, f, S_sym)
    print(f"[ASSEMBLE] Saved Touchstone S5P: {s5p_path}")

    # Generate equivalent 4-coil coupled SPICE subcircuit
    sub_path = os.path.join(workdir, f'xfmr_{tag}.sub')
    write_spice_subcircuit(sub_path, tag, L_diag, R_diag, K_mat)
    print(f"[ASSEMBLE] Saved SPICE subcircuit: {sub_path}")

    # Save summary npz
    out_npz = os.path.join(workdir, f'ex_{tag}_assembled.npz')
    np.savez(out_npz, f=f, S=S_sym, Z=Z, L1=L1, L2=L2, M=M, k=k_mag, Q1=Q1, Q2=Q2, R1=R1, R2=R2,
             L_branch=L_br, R_branch=R_br, K_mat=K_mat)
    print(f"[ASSEMBLE] Saved full dataset to {out_npz}")
    return out_npz

def write_touchstone_5port(path, f, S):
    with open(path, 'w') as out:
        out.write("! 5-Port S-parameters generated from OpenEMS FDTD\n")
        out.write("# HZ S RI R 50\n")
        for k, freq in enumerate(f):
            out.write(f"{freq:.6e}")
            for r in range(5):
                for c in range(5):
                    val = S[k, r, c]
                    out.write(f" {val.real:.8e} {val.imag:.8e}")
            out.write("\n")

def write_spice_subcircuit(path, tag, L_diag, R_diag, K_mat):
    with open(path, 'w') as out:
        out.write(f"* Physically consistent 4-branch SPICE model from OpenEMS 5-port FDTD ({tag})\n")
        out.write(f"* Guaranteed positive semidefinite inductance matrix\n")
        out.write(f"* Pins: outp outn vdd secp secn gnd\n")
        out.write(f".subckt xfmr_{tag} outp outn vdd secp secn gnd\n")
        out.write(f"Lpp xp1 vdd {L_diag[0]:.6e}\n")
        out.write(f"Rpp outp xp1 {max(R_diag[0], 0.05):.4f}\n")
        out.write(f"Lpn xn1 vdd {L_diag[1]:.6e}\n")
        out.write(f"Rpn outn xn1 {max(R_diag[1], 0.05):.4f}\n")
        out.write(f"Lsp xs1 gnd {L_diag[2]:.6e}\n")
        out.write(f"Rsp secp xs1 {max(R_diag[2], 0.05):.4f}\n")
        out.write(f"Lsn xs2 gnd {L_diag[3]:.6e}\n")
        out.write(f"Rsn secn xs2 {max(R_diag[3], 0.05):.4f}\n")
        out.write(f"* Mutual couplings (exact K-matrix)\n")
        out.write(f"K12 Lpp Lpn {K_mat[0, 1]:.5f}\n")
        out.write(f"K13 Lpp Lsp {K_mat[0, 2]:.5f}\n")
        out.write(f"K14 Lpp Lsn {K_mat[0, 3]:.5f}\n")
        out.write(f"K23 Lpn Lsp {K_mat[1, 2]:.5f}\n")
        out.write(f"K24 Lpn Lsn {K_mat[1, 3]:.5f}\n")
        out.write(f"K34 Lsp Lsn {K_mat[2, 3]:.5f}\n")
        out.write(f".ends xfmr_{tag}\n")

if __name__ == '__main__':
    tag = sys.argv[1] if len(sys.argv) > 1 else 'x185'
    assemble(tag)
