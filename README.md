# 10 GHz Transformer-Coupled Class-F23 LC VCO

**Technology:** IHP SG13G2 130 nm SiGe BiCMOS  
**Tools:** ngspice, Xyce, OpenVAF, openEMS, scikit-rf, Python  
**Status:** Pre-layout full-PDK simulation complete with symmetric broadband 3D EM transformer (`0.5–35 GHz` passive Vector Fitting) and unshielded tail-spiral models. Physical layout and phase-noise verification remain unfinished.

## Overview

This project explores a lower-power, approximately 10 GHz voltage-controlled oscillator using a cross-coupled SiGe HBT core and a vertically stacked transformer. The design combines a switched-capacitor bank for coarse tuning, MOS varactors for fine tuning, and a common-mode tail network intended to shape the second-harmonic impedance. It was benchmarked against a published IHP 130 nm SiGe BiCMOS VCO, with the aim of exploring a different architecture and reducing DC power. The output-power and implementation differences mean the simulated results are not a direct performance comparison.

I developed the circuit around the IHP SG13G2 open PDK and used open-source tools for transistor-level simulation and 3D electromagnetic exploration. A substantial part of the work involved resolving geometry and modeling flaws in that open-source stack—replacing an initial narrowband lumped fit and asymmetric EM structures with a symmetric 5-port transformer extraction, passive broadband Vector Fitting, and an unshielded tail spiral—while still noting that no validated autonomous-oscillator phase-noise analysis or physical layout was completed.

This repository should therefore be read as a **pre-layout design and investigation**, not as a completed or layout-verified RFIC.

## Design summary

### Active core and transformer

The oscillator core is a Class-C cross-coupled pair of `npn13G2l` SiGe HBTs driven through a capacitive collector-to-base divider (`100 fF / 55 fF`, `Rb_cc = 6 kΩ`) with `Cpri = 485 fF` to center oscillation around 10 GHz and keep reverse collector saturation (`Ic,min = -1.15 mA` mid-band) bounded across high-swing operation. It operates from a 1.2 V supply and uses a vertically stacked 1:1 transformer to couple the primary tank to the secondary-side tuning network and output buffer.

The finalized transformer uses vertically stacked 1:1 C-shaped rings (`D_out = 185 µm`, trace width `W = 20 µm`, gap `10 µm`; `TopMetal2` primary, `TopMetal1` secondary) surrounded by an exact x-symmetric closed halo guard ring (`z = 1.5 µm`, `808,640` FDTD cells in `openEMS`). From [`em/xfmr6_sym.py`](em/xfmr6_sym.py) and [`em/assemble_5port_sym.py`](em/assemble_5port_sym.py), the assembled 5-port Touchstone file ([`em/x185_sym_5port.s5p`](em/x185_sym_5port.s5p)) eliminates the earlier ground-frame skew (`|S44 - S55| = 0.0000`) and extracts `L_pri = 338.32 pH` (`R_pri = 1.22 Ω`, `Q_pri = 18.08`), `L_sec = 338.60 pH` (`R_sec = 1.53 Ω`, `Q_sec = 14.41`), and `|k_diff| = 0.7782` at `10.38 GHz`. To capture harmonic dispersion cleanly up to $3f_0$, [`em/vf_xfmr_sym.py`](em/vf_xfmr_sym.py) clamps a `0.023%` FDTD singular-value overshoot ($\sigma \le 0.9990$) via SVD and fits a passive-by-construction (`3` real, `6` complex poles, `fit_proportional=False`) SPICE macromodel ([`em/xfmr_x185_sym_vf2.sub`](em/xfmr_x185_sym_vf2.sub)), matching the openEMS 5-port differential tank impedance in `ngspice` `.ac` within **`0.524%` at `10.3 GHz`**, **`0.029%` at `20.6 GHz`**, and **`0.125%` at `30.9 GHz`**. (The earlier asymmetric [`em/xfmr6.py`](em/xfmr6.py) and narrowband [`em/xfmr_x185.sub`](em/xfmr_x185.sub) files remain in `em/` only for baseline comparison and auxiliary decks.)

### Tuning network

The secondary side uses a hybrid tuning arrangement:

- A 3-bit switched MOM capacitor bank provides coarse frequency steps.
- `sg13_lv_nmos` devices act as the capacitor-bank switches.
- `sg13_hv_svaricap` devices provide continuous fine tuning.

The real switch off-capacitance has a significant effect on the tuning range. With real PDK devices, the finalized symmetric broadband Class-C tank (`Cpri = 485 fF`) tunes continuously across **9.743–10.768 GHz (`9.99%`)** with **`+30.8` to `+38.1 MHz` overlap** across every adjacent sub-band (`000`–`111`).

![8-band tuning characteristic and sub-band overlap](docs/figures/tuning_curves.png)

### Tail network

A spiral inductor and capacitor network is connected in the common-mode tail path to present a high impedance near $2f_0$ and shape the second-harmonic tail voltage. The inductor is an 11-leg `TopMetal2` square spiral (`w = 8 µm`, `pitch = 12 µm`, `h0 = 41 µm`, `~90 µm` outer span, `TopMetal1` underpass).

An initial openEMS geometry ([`em/tail_spiral_em.py`](em/tail_spiral_em.py)) placed a solid PEC sheet directly underneath the spiral, inducing image currents that collapsed inductance to `270.6 pH` (`Q = 13.7`). The corrected extraction ([`em/tail_spiral_em_sym.py`](em/tail_spiral_em_sym.py), `214,368` FDTD cells → [`em/tail_spiral_sym.s2p`](em/tail_spiral_sym.s2p), [`em/tail_spiral_sym.sub`](em/tail_spiral_sym.sub)) replaces that solid sheet with a 15 µm hollow perimeter ground ring (zero metal beneath the turns), yielding **`L_tail = 534.4 pH`, `R_series = 2.32 Ω`, `Q_tail = 29.5`, and `C_sub = 14.1 fF` at `20.45 GHz`** (extracted from series differential $Z_{\mathrm{diff}}$). Re-tuning `Ctail = 62 fF` places the in-circuit tail impedance peak (`2141.8 Ω @ 21.44 GHz` with `28 fF` core common-mode loading) cleanly across the `19.49–21.54 GHz` $2f_0$ tuning span. Note that while `tail_spiral_sym.s2p` spans `0.5–40 GHz`, the SPICE representation `tail_spiral_sym.sub` remains a single-frequency (`20.45 GHz`) $\pi$-equivalent subcircuit rather than a multi-pole rational fit.

### Output buffer

A source-degenerated `sg13_lv_nmos` differential output buffer (`XM_b1/2`, `Reb = 18 Ω`, resistive-degenerated NMOS tail current source `XM_bt` + `Re_bt = 50 Ω`, AC-coupled via `Ccb = 18 fF`) isolates the transformer secondary from the external load. Because the corrected `Q_pri = 18.08` transformer nearly doubles tank swing (`1.975 Vpp,pri`, `1.830 Vpp,sec` mid-band), `Ccb` is scaled to `18 fF` to keep the buffer linear (`8.89%` SE THD mid-band, `2.67%` diff THD) without adding inductors or extra coil area; the deliberate trade-off is modest output power (`-14.32` to `-13.56 dBm` differential across `2×50 Ω` loads) with high isolation (`1.41 MHz` 360° VSWR `2:1` pulling, `-27.35 dB` differential `S22`).

## Simulation results

The results below are from pre-layout transistor-level transient simulations using IHP SG13G2 PDK models in `ngspice` (`set num_threads=1`), comparing the earlier **Lumped-EM Baseline** (`em/xfmr_x185.sub` + `em/tail_spiral.sub`) against the **Finalized Symmetric Broadband EM** decks (`em/xfmr_x185_sym_vf2.sub` + `em/tail_spiral_sym.sub`) now committed in `netlists/allem_*.cir`.

| Metric | Lumped-EM Baseline (`xfmr_x185` + `tail_spiral`) | Finalized Symmetric Broadband EM (`xfmr_x185_sym_vf2` + `tail_spiral_sym`) |
|---|---:|---:|
| **Supply Voltage ($V_{\mathrm{DD}}$)** | `1.2 V` | `1.2 V` |
| **Nominal Mid-Band Frequency ($f_0$)** | `10.2860 GHz` (`Cpri = 410 fF`) | **`10.1952 GHz`** (`Band 100`, `Vtune = 0.6 V`, `Cpri = 485 fF`) |
| **8-Band Tuning Span & Overlap** | `9.6884–11.0560 GHz` (`13.19%`, `+51.4` to `+63.2 MHz`) | **`9.7434–10.7679 GHz` (`9.99%`, `+30.8` to `+38.1 MHz` overlap)** |
| **Total DC Power ($P_{\mathrm{DC}}$)** | `7.39–7.41 mW` (`7.40 mW` mid-band) | **`7.44–7.45 mW`** (`7.45 mW` mid-band) |
| **Tank Differential Swing ($V_{\mathrm{pp,pri}} / V_{\mathrm{pp,sec}}$)** | `1.084 V / 1.025 V` (mid-band) | **`1.975 V / 1.830 V`** mid-band (`1.722–2.135 V` pri across bands) |
| **Buffered Differential Output Power** | `−15.69` to `−14.19 dBm` (`−14.69 dBm` mid) | **`−14.32` to `−13.56 dBm`** (`−13.70 dBm` / `0.181 Vpp` across `2×50 Ω` mid) |
| **Primary SE $H_2$** | `−39.04` to `−61.46 dBc` (`−57.20 dBc` mid) | **`−40.30` to `−54.19 dBc`** (`−43.99 dBc` mid-band, 40-pt sweep) |
| **Primary / Secondary Diff $H_3$** | `−35.70` to `−46.37` / `−31.77` to `−34.30 dBc` | **`−35.83` to `−67.77` / `−30.22` to `−37.51 dBc`** (`−41.01 / −32.74 dBc` mid) |
| **Buffer SE THD ($H_2 / H_3$ mid)** | `5.72%` to `8.55%` (`7.27%`, `−22.88 / −40.41 dBc`) | **`7.56%` to `9.82%`** (`8.89%`, `−21.45 / −31.50 dBc`, `Ccb = 18 fF`) |
| **VSWR 2:1 Load-Pull & Buffer $S_{22}$** | `4.74 MHz` / `−29.32 dB` (`Zout = 94.24−j3.31 Ω`) | **`1.41 MHz` / `−27.35 dB`** (`Zout = 92.23−j2.76 Ω`) |
| **Supply Pushing ($1.08\text{–}1.32\,\mathrm{V}$)** | `−7.21 MHz/V` | **`−3.3 MHz/V`** (`10.1960 → 10.1952 GHz`) |
| **HBT Self-Heating & 8-Finger Thermal** | `+1.10 K` (`selft=1`); `+1.572 K` coupled center (`+0.01 MHz`) | `+0.512 K` (`8×1` uncoupled) → **`+1.102 K` coupled center (`−0.07 MHz`)** |

These are **pre-layout simulation results**, not silicon measurements. Parametric Monte Carlo (`N = 30` across `011 @ 0 V` vs `100 @ 1.2 V` on the lumped-EM baseline) additionally gave mean overlap `+50.87 MHz` ($\sigma = 6.26\,\mathrm{MHz}$, $\min = +37.67\,\mathrm{MHz}$); the comparison with the reference paper remains a pre-layout architectural trade-off rather than a direct silicon comparison.

### Present passive EM & verification status

- **Symmetric 3D EM Transformer ([`em/xfmr6_sym.py`](em/xfmr6_sym.py) → [`em/x185_sym_5port.s5p`](em/x185_sym_5port.s5p)):** Enforcing $x \leftrightarrow -x$ mirror symmetry and a closed halo guard ring eliminates port asymmetry ($|S_{44} - S_{55}| = 0.0000$ vs. `0.1897`), yielding $L_p = 338.32\,\mathrm{pH}$, $R_p = 1.22\,\Omega$, $Q_p = 18.08$, $L_s = 338.60\,\mathrm{pH}$, $R_s = 1.53\,\Omega$, $Q_s = 14.41$, and $|k_{\mathrm{diff}}| = 0.7782$ at `10.38 GHz`.
- **Passive-by-Construction Broadband Vector Fitting ([`em/vf_xfmr_sym.py`](em/vf_xfmr_sym.py) → [`em/xfmr_x185_sym_vf2.sub`](em/xfmr_x185_sym_vf2.sub)):** SVD clamping ($\sigma \le 0.9990$) with `3` real + `6` complex poles (`fit_proportional=False`, `0.50–35.0 GHz`) achieves `raw_rms = 0.00044` (`is_passive = True`), matching `ngspice` `.ac` differential tank impedance within **`0.524%` (`10.3 GHz`), `0.029%` (`20.6 GHz`), and `0.125%` (`30.9 GHz`)**.
- **Unshielded Tail Spiral ([`em/tail_spiral_em_sym.py`](em/tail_spiral_em_sym.py) → [`em/tail_spiral_sym.s2p`](em/tail_spiral_sym.s2p), [`em/tail_spiral_sym.sub`](em/tail_spiral_sym.sub)):** Replacing the solid PEC sheet beneath the coil with a `15 µm` hollow perimeter ring restores `L_tail = 534.4 pH`, `R_series = 2.32 Ω`, `Q_tail = 29.5`, and `C_sub = 14.1 fF` at `20.45 GHz` (`Z_diff` extraction), moving the in-circuit tail resonance (`Ctl = 62 fF`) to `2141.8 Ω @ 21.44 GHz` (though `tail_spiral_sym.sub` remains a single-frequency $\pi$ subcircuit rather than a multi-pole VF model).

![Steady-state time-domain waveforms at nominal mid-band](docs/figures/steady_state_waveforms.png)

### Harmonic mitigation & cold-start results

Combining the capacitive Class-C base divider (`Ccp/Ccg = 100f/55f`), the unshielded `534.4 pH` (`Q = 29.5`) tail spiral (`Ctail = 62 fF`), the passive broadband transformer macromodel (`xfmr_x185_sym_vf2.sub`), and the degenerated NMOS differential buffer (`Reb = 18 Ω`, `Ccb = 18 fF`) reduces single-ended buffer 2nd harmonic at mid-band from `−11.8` to `−21.45 dBc` (SE THD `25.88% → 8.89%`, and `30.2% → 9.5%` at top band) and cuts `Pri Diff H3` from `−32.2` to `−41.01 dBc` and `Sec Diff H3` from `−26.9` to `−32.74 dBc` with lower total DC power (`7.45 mW` vs. `7.65 mW` pre-fix baseline). Unseeded `I_kick` cold startup (zero `.ic`) is verified at `TT 1.20 V 27°C`, `SS 1.08 V 27°C`, and `FF 1.32 V −40°C`. Full derivations, ablation, and 40-point / electrothermal data are documented in [`docs/harmonic_analysis.md`](docs/harmonic_analysis.md).

![Harmonic suppression and buffer THD reduction before vs after mitigation](docs/figures/harmonic_spectrum.png)

![Broadband VF2 transformer match, unshielded tail trap resonance, and cold-start PVT envelopes](docs/figures/impedance_and_startup.png)

### Cross-simulator check

I compared an HBT-core configuration with the transformer and tail passive models in ngspice and Xyce, using a fixed secondary tuning capacitor rather than the full MOS tuning bank. The two simulators produced oscillation frequencies of approximately 10.436 GHz and 10.427 GHz, respectively.

This was a limited cross-check of the earlier HBT-plus-lumped-EM passive configuration (`xfmr_x185.sub` + `tail_spiral.sub`, plus `test_xyce_nx4.cir` / `vco_f23_ngspice.cir`), not the multi-pole `xfmr_x185_sym_vf2.sub` macromodel. It does not mean that the complete design runs identically in both simulators: the PDK MOS and varactor models caused separate compatibility problems in Xyce.

## Open-source EDA work and toolchain issues

A large portion of this project involved getting the IHP PDK and RF structures to work in an open-source simulation flow. These issues affected what could be simulated and, just as importantly, which results could be trusted.

### ngspice, OpenVAF and IHP device models

The HBT and MOS devices required different setup paths:

- The `npn13G2l` VBIC HBT model required `set ngbehavior=hsa` in the ngspice setup and correctly scoped device parameters. Xyce also needed the VBIC parameters to be declared explicitly. Incorrect instance syntax, missing parameters or a misplaced model include could leave the circuit without the expected DC conduction or oscillation.
- The PSP103 MOS models required OpenVAF-compiled OSDI files to be loaded by ngspice, including the PSP103 and NQS model libraries. Missing or zero-length OSDI files caused model-loading failures or unusable simulation results. The devices also had to be instantiated as subcircuits rather than as native MOS primitives.
- The MOS varactor model required its own OpenVAF-compiled OSDI file. It worked in ngspice once loaded correctly, but the corresponding device was unsupported by the Xyce version used.
- Including both corner libraries and separately flattened device-model files caused duplicate subcircuit definitions. The simulator could ignore one of the definitions, making it important to keep the model include path unambiguous.

The practical lesson was that a successful netlist parse was not enough. I had to check model loading, DC operating points, device currents and transient behaviour before accepting a result.

### Xyce compatibility limits

Xyce was useful for checking the HBT core with passive models, but it did not support the complete PDK device set in the same way as ngspice.

The full MOS circuit encountered DC operating-point and numerical-convergence problems, and the SG13G2 MOS varactor model failed in Xyce with an unsupported device-type error. Xyce also uses a different netlist and output-control style: ngspice `.control` blocks are not accepted, and measurements and data output need to be expressed using Xyce-compatible commands. This meant maintaining a reduced Xyce test case rather than expecting the complete ngspice deck to run unchanged.

I therefore used Xyce for a narrower HBT-plus-passives cross-check rather than claiming full-circuit equivalence between the two simulators.

### Netlist and environment friction

The Windows project path contained spaces, which caused problems when resolving model-library and OSDI paths from WSL. I worked around this by using space-free paths and symlinks inside the Linux environment.

The coupled-inductor transformer also exposed initialization sensitivity. In Xyce, combining a transient `UIC` start with initial conditions on the external tank nodes, without consistently initializing the internal coupled-inductor nodes, produced large numerical excursions. Solving the DC operating point and then applying a startup perturbation was more stable for the cross-check deck.

These problems were not circuit-design improvements by themselves, but they consumed significant debugging effort and shaped which simulations were practical.

## 3D EM exploration and resolved passive models

The transformer and tail spiral were modelled with openEMS using individual port excitations and multiport S-parameter post-processing. The initial exploratory extractions revealed three geometry and macro-modeling defects, all of which are resolved in the active `allem_*.cir` simulation decks (`*_sym.*` / `*_vf2.sub`):

| Passive Structure | Initial Exploratory Model (Retained for Reference) | Finalized Model (Used in `netlists/allem_*.cir`) | Verified Improvement |
|---|---|---|---|
| **1:1 Stacked Transformer** (`D_out = 185 µm`, `W = 20 µm`, `TM2/TM1`) | `em/xfmr6.py` → `x185_5port.s5p` / lumped `xfmr_x185.sub` (`XMAX` truncated at `55 µm`, left-only ground strip, single-freq `R-L-K`) | `em/xfmr6_sym.py` + `vf_xfmr_sym.py` → `x185_sym_5port.s5p` / `xfmr_x185_sym_vf2.sub` (halo guard ring, `3R+6C` passive VF) | `S44 vs. S55` asymmetry: `0.1897 → 0.0000`; `Lp = 338.3 pH`, `Qp = 18.08`, `Ls = 338.6 pH`, `Qs = 14.41`, $\lvert k_{\mathrm{diff}} \rvert = 0.7782$; VF2 `.ac` error `0.524% / 0.029% / 0.125%` (`f0/2f0/3f0`) |
| **Tail Spiral Inductor** (`11`-leg `TM2`, `w = 8 µm`, `p = 12 µm`, `~90 µm`) | `em/tail_spiral_em.py` → `tail_spiral.s2p` / `tail_spiral.sub` (solid PEC sheet directly beneath turns) | `em/tail_spiral_em_sym.py` → `tail_spiral_sym.s2p` / `tail_spiral_sym.sub` (`15 µm` hollow perimeter ring, zero under-coil PEC) | `L_tail`: `270.6 → 534.4 pH`; `Q_tail`: `13.7 → 29.5` at `20.45 GHz`; `C_sub`: `25.0 → 14.1 fF`; in-circuit peak `431 → 2142 Ω` (`Ctl = 62 fF`) |

1. **Transformer ground-return asymmetry (Resolved):** `em/xfmr6_sym.py` and `em/assemble_5port_sym.py` enforce exact $x \leftrightarrow -x$ mirror symmetry (`XMIN, XMAX = ±(o+45)`) and a closed halo guard ring, eliminating the `~14.2 GHz` common-mode skew and port asymmetry.
2. **Tail spiral ground plane (Resolved):** `em/tail_spiral_em_sym.py` removes all PEC metal beneath the spiral turns, recovering the full unshielded inductance and doubling $Q_{\mathrm{tail}}$ at $2f_0$.
3. **Narrowband passive fitting (Resolved for transformer up to `35 GHz`):** `em/vf_xfmr_sym.py` clamps the tiny `0.023%` FDTD numerical overshoot ($\max(\sigma) = 1.00023 \to \le 0.9990$) and synthesizes `em/xfmr_x185_sym_vf2.sub` (`raw_rms = 0.00044`, `is_passive = True` by construction), capturing interwinding capacitance and high-order pole dispersion through $3f_0$. Note that `em/tail_spiral_sym.sub` remains a single-frequency (`20.45 GHz`) lumped $\pi$-network (`L, R, Csub1, Csub2`) rather than a broadband VF subcircuit.

The original exploratory EM files remain in `em/` solely to preserve reproducibility for the earlier reference decks (`test_xyce_nx4.cir`, `vco_f23_ngspice.cir`).

## What is complete and what is not

### Completed

- Developed the pre-layout Class-C cross-coupled SiGe HBT VCO architecture and full-PDK simulation decks (`ngspice` with `set num_threads=1`).
- Resolved the openEMS transformer asymmetry, removed the tail-spiral under-coil PEC sheet, and synthesized a strictly passive broadband `(3R, 6C)` Vector Fitting macromodel (`xfmr_x185_sym_vf2.sub`, `0.5–35 GHz`).
- Verified all 5 corners, 40-point 8-band tuning (`9.743–10.768 GHz`, `+30.8` to `+38.1 MHz` overlap), unseeded `I_kick` cold startup (`TT 1.20 V`, `SS 1.08 V`, `FF 1.32 V −40°C`), VSWR `2:1` load-pull (`1.41 MHz`), buffer `S22` (`−27.35 dB`), supply pushing (`−3.3 MHz/V`), and 8-finger coupled electrothermal stability (`npn13G2l_5t`).
- Cross-checked a reduced HBT-plus-passives configuration between `ngspice` and `Xyce`.

### Not completed

- No physical layout of this IHP SG13G2 transformer VCO was created.
- DRC, LVS, and RCLK parasitic extraction were not run.
- High-temperature (`>= 85°C`) full-PDK transient corners remain blocked in `ngspice` by the `mosvar.osdi` well-node `NaN` issue.
- No authoritative autonomous-oscillator phase-noise result was obtained (no PSS/PNOISE or harmonic-balance periodic-noise path); no verified phase-noise figure, FoM, or FoM_T is claimed.

## Possible next steps

1. Complete a physical layout of the finalized symmetric EM structures and PDK actives, run DRC/LVS, and re-simulate with full RCLK parasitic extraction.
2. Verify autonomous phase noise ($\mathcal{L}(\Delta f)$ and FoM) across all bands using a commercial/HB PSS+PNOISE flow (`SpectreRF` / `ADS` / `Xyce` HB if varactor compatibility is added).
3. Resolve elevated-temperature `mosvar.osdi` convergence to extend verification across `−40°C` to `+125°C` automotive/industrial corners.

## Repository contents

- `netlists/allem_mid.cir`, `netlists/allem_bot.cir`, `netlists/allem_top.cir`, `netlists/allem_load25.cir`, `netlists/allem_load100.cir` — real-PDK VCO transient decks using `xfmr_x185_sym_vf2.sub` and `tail_spiral_sym.sub` (`netlists/.spiceinit` for `ngspice`).
- `results/all_em_verified_results.json` — corner-run summary results.
- `netlists/vco_f23_ngspice.cir`, `netlists/test_xyce_nx4.cir` — earlier lumped and cross-simulator decks.
- `em/xfmr6_sym.py`, `em/assemble_5port_sym.py`, `em/x185_sym_5port.s5p`, `em/vf_xfmr_sym.py`, `em/xfmr_x185_sym_vf2.sub` — finalized symmetric transformer openEMS model, 5-port Touchstone data, and strictly passive broadband VF2 SPICE macromodel.
- `em/tail_spiral_em_sym.py`, `em/tail_spiral_sym.s2p`, `em/tail_spiral_sym.sub` — finalized unshielded tail-spiral openEMS model, Touchstone data, and SPICE subcircuit.
- `em/xfmr6.py`, `em/x185_model.xml`, `em/x185_5port.s5p`, `em/xfmr_x185.sub`, `em/tail_spiral_em.py`, `em/tail_spiral_model.xml`, `em/tail_spiral.s2p`, `em/tail_spiral.sub`, `em/assemble_5port.py`, `em/assemble_spiral.py`, `em/spiral_L.py` — earlier baseline EM exploration files preserved for reference.
- `models/` — local IHP SG13G2 SPICE device-model libraries and parameter files.
- `docs/harmonic_analysis.md` — deep spectrum analysis, mathematical derivations, mitigation trade-offs, and Section 5 symmetric broadband EM + electrothermal results.
- `docs/figures/` — MATLAB-style simulation plots (`tuning_curves.png`, `steady_state_waveforms.png`, `harmonic_spectrum.png`, `impedance_and_startup.png`) rendered directly from `ngspice` data.

The repository also preserves earlier GPDK045 NMOS VCO precursor material (`A08_CC_VCO_Cell.gds` and `README_old.md`) created with the earlier Cadence/HFSS workflow. That work was a precursor and is **not** the physical layout of the IHP SG13G2 transformer-coupled design described here; the IHP design itself has no GDS layout in this repository.

## Reference design

Ö. Özkan et al., “A Low Phase Noise Cross-Coupled VCO for X-Band Applications in 0.13 µm SiGe BiCMOS Technology,” IEEE MWSCAS, 2024.

The paper was used as a technology and architecture reference. The results in this repository are pre-layout simulations and should not be interpreted as a direct reproduction of the paper's measured performance.
