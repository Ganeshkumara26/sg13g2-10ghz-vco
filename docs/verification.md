# Simulation results

The numbers in this file are from the latest set of decks in `netlists/`: `allem_mid.cir`, `allem_bot.cir`, `allem_top.cir`, `allem_load25.cir` and `allem_load100.cir`. They use `xfmr_x185_sym_vf2.sub` for the transformer and `tail_spiral_sym.sub` for the tail spiral. The runs were made with ngspice 46 or later, `set num_threads=1`, Gear integration and a 33–35 ns measurement window.

There are some older results in the project from the first lumped-passive version. I have kept those where they help explain an experiment, but they are not mixed into the tables below. The latest capacitor values are `Cpri = 485 fF`, `Ctail = 62 fF` and `Ccb = 18 fF`.

## Nominal run

At bank code `100`, `Vtune = 0.6 V`, `VDD = 1.2 V` and 27 °C, `allem_mid.cir` settles at 10.1952 GHz. The primary tank swings to 1.975 Vpp differentially and the secondary to 1.830 Vpp. The buffer delivers 0.181 Vpp differentially into the two 50 Ω loads, or −13.70 dBm, while the whole circuit draws 7.45 mW.

The supply current in this run is about 6.21 mA. The approximate power split is 4.589 mW in the oscillator core, 0.540 mW in the reference-bias mirror and 2.266 mW in the output buffer. The buffer is a sizeable part of the power, but it avoids adding another on-chip inductor or output balun.

## Tuning

I swept all eight switch-bank codes with five varactor control voltages (`0.0`, `0.3`, `0.6`, `0.9` and `1.2 V`). That gives 40 operating points. The full range is 9.7434–10.7679 GHz, or 9.99%. Each neighbouring band overlaps; the smallest overlap is 30.76 MHz.

The table below shows the bottom, middle and top varactor settings for each code. The other two settings are included in the 40-point sweep data.

| Bank code | `f0` at 0.0 / 0.6 / 1.2 V (GHz) | Span (MHz) | Average `KVCO` (MHz/V) | Primary differential swing (Vpp) | Overlap with next band |
|---|---|---:|---:|---:|---:|
| `000` | 10.5975 / 10.7101 / 10.7679 | 170.5 | 142.0 | 2.096–2.135 | Top band |
| `001` | 10.4687 / 10.5789 / 10.6356 | 166.9 | 139.1 | 2.069–2.121 | 38.11 MHz |
| `010` | 10.3405 / 10.4483 / 10.5036 | 163.1 | 135.9 | 2.031–2.094 | 34.89 MHz |
| `011` | 10.2173 / 10.3227 / 10.3770 | 159.7 | 133.1 | 1.985–2.061 | 36.46 MHz |
| `100` | 10.0917 / 10.1952 / 10.2480 | 156.3 | 130.3 | 1.916–2.003 | 30.76 MHz |
| `101` | 9.9740 / 10.0752 / 10.1268 | 152.8 | 127.4 | 1.857–1.953 | 35.11 MHz |
| `110` | 9.8564 / 9.9556 / 10.0060 | 149.5 | 124.6 | 1.790–1.892 | 31.98 MHz |
| `111` | 9.7434 / 9.8408 / 9.8901 | 146.6 | 122.2 | 1.722–1.830 | Bottom band |

![Tuning curves and overlap](figures/tuning_curves.png)

The tuning span is narrower than the earlier 13.19% result. The newer transformer extraction has a different inductance and Q, so the primary capacitance had to be changed from 410 fF to 485 fF. The real PDK switch off-capacitance also loads the bank. The 13.19% number belongs to the earlier lumped-passive circuit, not this 40-point run.

## Three frequency bands and two load checks

These are the five committed transient decks. The first three cover the bottom, middle and top of the tuning range with 50 Ω loads. The other two keep the middle-band bias and change the output load.

| Deck | Load | `f0` (GHz) | Primary / secondary swing (Vpp) | Buffer swing (Vpp) | `PDC` (mW) | Differential output power (dBm) | Buffer SE THD |
|---|---:|---:|---:|---:|---:|---:|---:|
| `allem_bot` | 50 Ω | 9.7434 | 1.722 / 1.685 | 0.171 | 7.44 | −14.32 | 7.56% |
| `allem_mid` | 50 Ω | 10.1952 | 1.975 / 1.830 | 0.181 | 7.45 | −13.70 | 8.89% |
| `allem_top` | 50 Ω | 10.7680 | 2.135 / 1.835 | 0.182 | 7.45 | −13.56 | 9.51% |
| `allem_load25` | 25 Ω | 10.1957 | 1.976 / 1.830 | 0.093 | 7.45 | −16.47 | 9.55% |
| `allem_load100` | 100 Ω | 10.1942 | 1.974 / 1.829 | 0.344 | 7.44 | −11.19 | 7.66% |

The load checks are not a substitute for a pad, package or antenna model. They just show what happens when the resistive load in this testbench is changed.

## Harmonics

The harmonic values below are from coherent FFT processing of the transient waveforms. The variable-step simulation output is resampled onto a uniform grid and the FFT window is chosen to contain an integer number of cycles. The mid-band results are:

| Quantity | Result |
|---|---:|
| Primary single-ended H2 | −43.99 dBc |
| Primary differential H3 | −41.01 dBc |
| Secondary differential H3 | −32.74 dBc |
| Buffer single-ended H2 | −21.45 dBc |
| Buffer single-ended THD | 8.89% |
| Buffer differential THD | 2.67% |

Across the 40-point tuning sweep, buffer single-ended THD ranges from 7.56% to 9.82%. Primary single-ended H2 ranges from −54.19 to −40.30 dBc, and secondary differential H3 ranges from −37.51 to −30.22 dBc. The per-node spectrum and the earlier diagnostic experiments are in [`harmonic_analysis.md`](harmonic_analysis.md).

![Harmonic spectrum](figures/harmonic_spectrum.png)

## Startup

For the startup check I removed the tank `.ic` seeds and applied a 25 µA, 100 ps differential current kick across `outp` and `outn`. The following cases built up and settled:

| Corner | Supply and temperature | Band | Settled frequency | Primary swing | DC power |
|---|---|---|---:|---:|---:|
| TT | 1.20 V, 27 °C | `100` | 10.1951 GHz | 1.976 Vpp | 7.45 mW |
| SS | 1.08 V, 27 °C | `111` | 9.7357 GHz | 1.540 Vpp | 5.48 mW |
| FF | 1.32 V, −40 °C | `000` | 10.8011 GHz | 2.377 Vpp | 10.15 mW |

The measured 10–90% envelope rise times were 2.1–3.9 ns for TT, 3.5–5.9 ns for SS and 1.1–2.3 ns for FF. These are transient startup checks with a prescribed kick; they are not a statistical startup-yield analysis.

![Impedance and startup plots](figures/impedance_and_startup.png)

## Output matching and supply sensitivity

The differential output impedance from the small-signal AC test is `92.23 − j2.76 Ω` at 10.195 GHz, corresponding to `S22 = −27.35 dB` against a 100 Ω differential reference. This is pre-pad and does not include bondpad or ESD parasitics.

For the load-pull test I swept eight phases around a VSWR 2:1 circle (`|ΓL| = 1/3`) at the middle band. The oscillator frequency moved from 10.19430 to 10.19571 GHz, a peak-to-peak shift of 1.41 MHz. The test uses ideal RF chokes and DC-blocking capacitors to preserve the buffer bias; it is not a package-level load-pull simulation.

With `Vtune` and bank code fixed, sweeping `VDD` from 1.08 to 1.32 V gives a net supply pushing of about −3.3 MHz/V. This is from the simulated frequency change, not a measured silicon value.

## Self-heating check

The PDK HBT model includes self-heating. I also made an eight-finger model (`npn13G2l_5t`) to include a static inter-finger thermal coupling approximation and the power-dependent thermal resistance term used in the cited model work.

In the split eight-device model, the uncoupled self-heating case gives about +0.512 K per finger. With the coupling terms enabled, the centre fingers reach about +1.102 K and the outer fingers about +0.915 K. The frequency shift between the uncoupled and coupled versions is about −0.07 MHz.

There is an important caveat here: the split `Nx = 1` model has a different PDK parasitic scaling from the monolithic `Nx = 8` device. Its absolute oscillation frequency is about 49 MHz away from the monolithic-deck result. I use this run to examine the temperature profile and coupling effect, not as a replacement for the nominal circuit frequency result.

## A Monte Carlo result from the earlier deck

A 30-run capacitor / inductor / varactor perturbation sweep was run on the earlier 410 fF lumped-passive design. It gave positive overlap in all 30 runs, with a mean of 50.87 MHz and a minimum of 37.67 MHz. This was not repeated on the current 485 fF symmetric broadband version. It should not be used as evidence of statistical yield for the latest circuit.

## Things I have not verified

- There is no physical layout of the SG13G2 VCO in this repository. DRC, LVS and RCLK parasitic extraction have not been run.
- There is no validated autonomous-oscillator phase-noise result. I have not reported `L(Δf)`, FoM or FoM_T.
- The full-PDK high-temperature runs fail at 70 °C and above in the current ngspice/OpenVAF setup because `mosvar.osdi` produces a NaN operating-point result. A linear-capacitor substitution at 125 °C was only used to isolate the model problem; it is not a valid full-PDK hot-corner result.
- Xyce was used for a reduced HBT-plus-passives check. It did not run the full MOS tuning network, and it was not a second-simulator verification of the final complete circuit.
- The tail spiral's Touchstone data is broadband, but the SPICE subcircuit currently used in the oscillator is a single-frequency pi equivalent around 20.45 GHz.

The figures and summary data are generated from the transient and AC runs. The scripts and source decks are kept alongside the model files in `em/`, `netlists/` and `results/`.
