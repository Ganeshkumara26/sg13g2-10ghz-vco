# 10 GHz Transformer-Coupled Class-F23 VCO

This is my B.Tech honours project on a voltage-controlled oscillator using the IHP SG13G2 130 nm SiGe BiCMOS open PDK. The circuit is built around a cross-coupled SiGe HBT pair and a vertically stacked 1:1 transformer. I used the transformer to keep the oscillator core and the tuning network on separate sides, so the secondary can use a switched capacitor bank and a MOS varactor without sharing the collector-side DC bias.

The target was an oscillator around 10 GHz that could run from a 1.2 V supply. I also wanted to see how much of the design could be checked with an open-source flow, including the passive structures rather than treating the transformer and spiral as ideal inductors. The work here is still pre-layout: the results are from circuit simulation and 3D EM extraction, not from a finished IC.

## Circuit

The primary tank uses a Class-C cross-coupled `npn13G2l` HBT core. A capacitive collector-to-base divider (`100 fF / 55 fF`, with `Rb_cc = 6 kΩ`) limits the base swing. The transformer is made from vertically stacked C-shaped windings: the primary is on `TopMetal2` and the secondary is on `TopMetal1`.

On the secondary side, a 3-bit switched MOM capacitor bank selects the coarse tuning band and `sg13_hv_svaricap` devices provide fine tuning. The common-mode tail path has an 11-leg `TopMetal2` spiral and a capacitor to create an impedance peak near the second harmonic. An NMOS differential buffer is connected to the secondary output. It uses source degeneration and a resistively degenerated tail rather than adding another on-chip inductor.

The main passive models used in the latest simulations are `xfmr_x185_sym_vf2.sub` for the transformer and `tail_spiral_sym.sub` for the tail spiral. The transformer model is derived from a symmetric five-port openEMS extraction and a broadband vector fit. The tail spiral is represented by a lumped pi model at 20.45 GHz; it is not a broadband rational model.

## Results

The latest `ngspice` runs use the symmetric broadband transformer model, the corrected tail-spiral model and the re-centred capacitor values (`Cpri = 485 fF`, `Ctail = 62 fF`, `Ccb = 18 fF`). At the nominal point (bank code `100`, `Vtune = 0.6 V`, `VDD = 1.2 V`, 27 °C), the oscillator settles at 10.1952 GHz and draws about 7.45 mW.

| Result | Latest simulated value |
|---|---:|
| Continuous tuning range | 9.7434–10.7679 GHz |
| Fractional tuning range | 9.99% |
| Minimum adjacent-band overlap | 30.76 MHz |
| DC power across the 40-point sweep | 7.44–7.45 mW |
| Mid-band primary / secondary differential swing | 1.975 / 1.830 Vpp |
| Mid-band differential output power | −13.70 dBm into 2 × 50 Ω |
| Mid-band buffer single-ended THD | 8.89% |
| Mid-band primary / secondary differential H3 | −41.01 / −32.74 dBc |
| Mid-band buffer single-ended H2 | −21.45 dBc |

There is a trade-off here: the buffer is reasonably linear and I did not add an output balun, but the differential output power is still modest. The full tuning and load-corner numbers are in [`docs/verification.md`](docs/verification.md).

## Transformer and tail spiral

I modelled the stacked transformer and the tail spiral in openEMS and used the extracted data in the SPICE circuit. The transformer extraction is symmetric about the x-axis and its fitted model is passive over 0.5–35 GHz. Around 10.38 GHz, the extracted primary and secondary inductances are 338.32 pH and 338.60 pH, with Q values of 18.08 and 14.41 respectively. The differential coupling factor is about 0.778.

The tail-spiral extraction gives 534.4 pH and Q = 29.5 at 20.45 GHz. The geometric setup and the checks on both passive structures are described in [`docs/technical_details.md`](docs/technical_details.md).

For the harmonic measurements, I resampled the transient waveforms onto a uniform grid over an integer number of cycles. This matters because the adaptive time steps in the simulation are not evenly spaced. The node-by-node spectrum and the calculations behind it are in [`docs/harmonic_analysis.md`](docs/harmonic_analysis.md).

## Tools and simulation

- IHP SG13G2 open PDK device models
- `ngspice` for transistor-level transient and AC simulation
- OpenVAF for compiling the PSP103 MOS and varactor models
- openEMS for 3D electromagnetic extraction
- scikit-rf for Touchstone processing and vector fitting
- Xyce for a limited cross-check of the HBT core with passive models
- Python for sweeps, waveform processing and plotting

## Limitations

There is no physical layout of this VCO in the repository. DRC, LVS and RCLK parasitic extraction have not been run. I also do not have a verified autonomous-oscillator phase-noise result, so there is no phase-noise number or oscillator FoM claimed here.

The full SG13G2 varactor model also prevents the hot-temperature transient checks from completing in the current `ngspice` setup: the `mosvar.osdi` model produces a NaN operating-point failure from 70 °C in the tested runs. Xyce was useful for a reduced HBT-plus-passives comparison, but it did not run the full MOS tuning network. These limits are described in [`docs/verification.md`](docs/verification.md) and [`docs/technical_details.md`](docs/technical_details.md).

## Files in this repository

- `em/` — openEMS geometries, Touchstone files, passive subcircuits and vector-fitting scripts.
- `netlists/` — the `allem_*.cir` simulation decks and comparison decks.
- `models/` — local IHP SG13G2 device-model files used by the simulations.
- `results/` — sweep and verification summaries.
- `docs/` — harmonic analysis, EM/toolchain notes and simulation results.
- `A08_CC_VCO_Cell.gds` and `README_old.md` — material from an earlier GPDK045 NMOS VCO exercise. This GDS is not the layout of the SG13G2 design described above.

The repository includes an MIT `LICENSE` file.

## Reference

Ö. Özkan et al., “A Low Phase Noise Cross-Coupled VCO for X-Band Applications in 0.13 µm SiGe BiCMOS Technology,” IEEE MWSCAS, 2024. I used this as a technology and architecture reference. The results here are pre-layout simulations with a different output-power level; they are not a reproduction of the paper's measured silicon results.
