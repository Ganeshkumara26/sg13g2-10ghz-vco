# EM extraction and simulator notes

These are my notes on the passive extractions and the simulator setup. I have kept the first extraction files in the repository because they help explain a few of the checks. The latest `allem_*.cir` runs use the symmetric transformer fit and the unshielded tail-spiral model described below.

## Transformer

The transformer is a vertically stacked pair of C-shaped windings. The primary is on `TopMetal2`; the secondary is on `TopMetal1`. Both have an outer diameter of 185 µm, a 20 µm trace width and a 10 µm split. The primary centre tap is connected to `VDD`, while the secondary centre tap is brought to the ground reference through a via column.

The openEMS model uses the SG13G2 metal stack and substrate parameters. Each winding terminal is excited with a 50 Ω lumped port. After the FDTD run, the five-port Touchstone data is converted to an impedance matrix using

\[
\mathbf{Z}(f)=50(\mathbf{I}+\mathbf{S})(\mathbf{I}-\mathbf{S})^{-1}.
\]

I used the differential combinations of the port impedances to extract the winding inductances, losses and mutual coupling. For example,

\[
Z_{\mathrm{pri,diff}}=Z_{11}+Z_{22}-Z_{12}-Z_{21},
\]

\[
Z_{\mathrm{sec,diff}}=Z_{44}+Z_{55}-Z_{45}-Z_{54}.
\]

The corresponding inductance and Q are calculated from the imaginary and real parts of the differential impedance. The mutual term is formed from the cross-winding ports, and the differential coupling is calculated as \(|M_{\mathrm{diff}}|/\sqrt{L_{\mathrm{pri}}L_{\mathrm{sec}}}\).

### The first geometry

The first geometry in `em/xfmr6.py` was not actually symmetric. The right edge of the simulation domain stopped at `x = 55 µm`, even though the winding extended farther out. The ground-return strip was also only on the left side. In the extracted data, the two secondary port reflections differed by as much as `|S44 - S55| = 0.1897`. With the centre tap grounded, this geometry also produced a common-mode feature near 14.2 GHz.

I changed the domain limits to `±(o + 45)` and made the ground return a closed, symmetric halo. The new geometry is in `em/xfmr6_sym.py`. Since the two sides are now mirror images, `em/assemble_5port_sym.py` only needs to simulate three unique ports and reconstruct the other two by symmetry. The assembled file therefore has `|S44 - S55| = 0.0000`. That is a consistency check on the symmetric geometry and assembly, not an independent measurement of a fabricated transformer.

At 10.383 GHz, the two extractions give:

| Parameter | First extraction | Symmetric extraction |
|---|---:|---:|
| Primary L / R / Q | 362.51 pH / 1.48 Ω / 15.94 | 338.32 pH / 1.22 Ω / 18.08 |
| Secondary L / R / Q | 363.56 pH / 1.79 Ω / 13.28 | 338.60 pH / 1.53 Ω / 14.41 |
| Differential coupling | 0.7911 | 0.7782 |
| `max |S44 - S55|` | 0.1897 | 0.0000 |

The symmetric transformer data is intended for use from 0.5 to 35 GHz. Above about 48 GHz the Gaussian excitation has very little energy, so the ratio used to recover the S-parameters starts amplifying numerical noise. I mask the data above 35 GHz rather than treating those points as meaningful.

## Tail spiral

The tail network is an 11-leg square spiral in `TopMetal2`, with 8 µm traces and 12 µm pitch. It has a `TopMetal1` underpass. It sits between `tail` and `tsrc` and is used with a capacitor to create a high impedance near `2f0`.

The first openEMS model had a solid PEC sheet directly below the turns. The extracted inductance was only 270.6 pH at 20.45 GHz, much lower than the roughly 480–510 pH suggested by the planar estimate. I checked the port termination and the two-port differential impedance before changing the geometry. The drop was not a de-embedding mistake: the sheet was close enough to the coil to support image currents that opposed the coil's magnetic field. It also increased the extracted substrate capacitance.

In `em/tail_spiral_em_sym.py` I removed the metal below the turns and kept a 15 µm hollow perimeter ground ring with return fingers at the ports. The updated extraction is:

| Frequency | L | R | Q | Extracted substrate C |
|---:|---:|---:|---:|---:|
| 5.04 GHz | 510.0 pH | 2.92 Ω | 5.5 | 14.9 fF |
| 9.98 GHz | 509.0 pH | 2.54 Ω | 12.6 | 14.4 fF |
| 14.92 GHz | 518.4 pH | 2.55 Ω | 19.0 | 14.1 fF |
| 20.45 GHz | 534.4 pH | 2.32 Ω | 29.5 | 14.1 fF |
| 24.99 GHz | 553.9 pH | 2.29 Ω | 38.0 | 14.0 fF |
| 29.93 GHz | 580.9 pH | 2.53 Ω | 43.2 | 14.0 fF |

The final circuit uses `Ctail = 62 fF`. With the extracted pad capacitance and the estimated common-mode loading from the core, the in-circuit impedance peak is 2141.8 Ω at 21.44 GHz. This is close to the `2f0` region of the tuning range.

One limitation is worth keeping visible: `tail_spiral_sym.s2p` contains the broadband 0.5–40 GHz EM data, but `tail_spiral_sym.sub` is a single-frequency pi-equivalent model based on the 20.45 GHz extraction. It should not be described as a broadband rational model.

## Transformer model for the SPICE runs

The first transformer SPICE model, `xfmr_x185.sub`, is a lumped coupled-inductor representation fitted around the fundamental. It is useful around 10 GHz, but it does not include all of the distributed effects visible in the five-port EM data. Its S-parameter RMS difference grows from 0.0976 near 10.18 GHz to 0.2122 near 20.47 GHz and 0.3490 near 30.75 GHz. That matters here because the second and third harmonics are part of the analysis.

I used scikit-rf's vector-fitting implementation in `em/vf_xfmr_sym.py` to make a frequency-dependent model over 0.5–35 GHz. Two things needed attention.

First, I set `fit_proportional=False`. A non-zero proportional term in

\[
S(s)=\sum_n\frac{R_n}{s-a_n}+D+sE
\]

grows with frequency. I wanted a proper model with a constant feedthrough term, not a term that keeps increasing outside the fitted range.

Second, the FDTD S-parameter data had a small singular-value overshoot: the maximum was 1.000230. Running the normal passivity-enforcement step after fitting changed the fit too much around the fundamental. In one test the tank impedance peak fell from 439.50 Ω to 307.50 Ω, even though the higher-frequency checks looked closer. Instead, I used an SVD clamp before fitting, limiting the singular values to 0.9990 for the data up to 35 GHz.

The resulting `em/xfmr_x185_sym_vf2.sub` uses three real poles and six complex pole pairs, with `raw_rms = 0.00044` and `is_passive = True`. The AC comparison against the EM data gives:

| Frequency | EM impedance | Vector-fit model | Difference |
|---:|---:|---:|---:|
| 10.3 GHz | 439.50 Ω | 437.60 Ω | 0.524% |
| 20.6 GHz | 6.49 Ω | 6.49 Ω | 0.029% |
| 30.9 GHz | 46.42 Ω | 46.40 Ω | 0.125% |

These are checks at selected frequencies, not a claim that every quantity in the full circuit has been validated to the same error across the whole band.

The fitted subcircuit has five external pins (`p1` through `p5`). It uses internal zero-volt sense sources and 50 Ω terminations to global ground as part of the exported network representation; it is not interchangeable pin-for-pin with the earlier six-pin lumped `xfmr_x185` subcircuit.

## Getting the device models to run

A fair amount of time went into the simulator setup. The circuit itself was not the only source of failed runs.

- The VBIC HBT model needs `set ngbehavior=hsa` in the ngspice setup. The HBTs are instantiated as subcircuits with explicit `Nx` parameters.
- The PSP103 MOS models and the high-voltage varactor model need OpenVAF-compiled OSDI files. In particular, a zero-length `psp103_nqs.osdi` file made the MOS model unusable. The devices are instantiated through their model subcircuits rather than as native MOS primitives.
- Including both the corner libraries and older flattened model files caused duplicate subcircuit definitions. The current decks use the corner libraries without the extra flattened includes.
- Paths containing spaces caused model and OSDI includes to fail when the project was run through WSL. Space-free paths and symlinks fixed that problem.
- On the machine used for these runs, ngspice's default OpenMP threading could stall long transients. `set num_threads=1` made the runs repeatable and much faster.

The high-temperature problem is still present. The full circuit fails to converge at 70 °C and above in the tested ngspice runs because `mosvar.osdi` returns NaN in the well-current calculation. Replacing only the varactor with a 54 fF linear capacitor allows the 125 °C test deck to converge, which points to the varactor model rather than the oscillator core. That substitution is only a diagnostic; it is not a full-PDK hot-corner result.

I also tried Xyce 7.8. It was useful for a reduced HBT-plus-passives check, but not for the complete circuit. The varactor model is unsupported in this setup, the full MOS circuit had convergence problems, and the netlist control syntax differs from ngspice. A reduced comparison gave 10.436 GHz in Xyce and 10.427 GHz in ngspice. This is not a cross-check of the full tuning network or the final broadband transformer model.

## What these models do not cover

The openEMS work is an extraction of the passive geometries, not a finished physical layout. The active devices and their routing have not been laid out, and there is no DRC, LVS or post-layout extraction. Also, neither ngspice nor the Xyce flow used here provided a validated autonomous PSS/PNOISE or harmonic-balance noise analysis for this oscillator. For that reason I have not reported phase noise or a VCO figure of merit.
