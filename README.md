# 10 GHz Transformer-Coupled Class-F23 LC VCO

**Technology:** IHP SG13G2 130 nm SiGe BiCMOS  
**Tools:** ngspice, Xyce, OpenVAF, openEMS, Python  
**Status:** Pre-layout circuit simulation and exploratory 3D EM work completed. Physical design and measured phase-noise verification remain unfinished.

## Overview

This project explores a lower-power, approximately 10 GHz voltage-controlled oscillator using a cross-coupled SiGe HBT core and a vertically stacked transformer. The design combines a switched-capacitor bank for coarse tuning, MOS varactors for fine tuning, and a common-mode tail network intended to shape the second-harmonic impedance. It was benchmarked against a published IHP 130 nm SiGe BiCMOS VCO, with the aim of exploring a different architecture and reducing DC power. The output-power and implementation differences mean the simulated results are not a direct performance comparison.

I developed the circuit around the IHP SG13G2 open PDK and used open-source tools for transistor-level simulation and 3D electromagnetic exploration. A substantial part of the work was also understanding the limits of that toolchain: device models did not behave consistently across simulators, the EM structures exposed geometry mistakes, and the available open-source flow did not provide a validated autonomous-oscillator phase-noise analysis path.

This repository should therefore be read as a **pre-layout design and investigation**, not as a completed or layout-verified RFIC.

## Design summary

### Active core and transformer

The oscillator core is a differential cross-coupled pair of `npn13G2l` SiGe HBTs. It operates from a 1.2 V supply and uses a vertically stacked 1:1 transformer to couple the primary tank to the secondary-side tuning network and output buffer.

The transformer was modelled in openEMS and its multiport response was exported as Touchstone data. For transient circuit simulations, that data was represented by a lumped coupled-inductor model. The model used in the oscillator decks is a simplified fit around the operating frequency; it is not a broadband equivalent of the complete five-port EM structure. This limitation matters when interpreting harmonic behaviour away from the fit frequency.

### Tuning network

The secondary side uses a hybrid tuning arrangement:

- A 3-bit switched MOM capacitor bank provides coarse frequency steps.
- `sg13_lv_nmos` devices act as the capacitor-bank switches.
- `sg13_hv_svaricap` devices provide continuous fine tuning.

The real switch off-capacitance has a significant effect on the tuning range. Earlier ideal-switch simulations suggested a wider range, but those results did not represent the parasitics of the PDK devices. With the real devices, the simulated tuning range was approximately 13.6% across eight overlapping bands.

### Tail network

A spiral inductor and capacitor network is connected in the common-mode tail path. It is intended to present a high impedance near twice the oscillation frequency, shaping the second-harmonic tail voltage.

The tail spiral was also explored in openEMS. The initial EM geometry included a solid PEC sheet directly below the spiral. That sheet changed the extracted inductance substantially, so the current EM result should not be treated as a final representation of the intended on-chip structure. The SPICE model was retuned to place the impedance peak near the desired frequency, but the geometry still needs to be corrected and re-extracted.

### Output buffer

A small differential HBT buffer is coupled to the transformer secondary. It isolates the primary tank from the external load, but the simulated output power is modest. The buffer was intentionally kept small in this version of the design; the output-power result should be considered alongside the lower loading and power figures rather than as a standalone performance claim.

## Simulation results

The results below are from transistor-level transient simulations using IHP SG13G2 device models in ngspice. The passive elements were represented by EM-informed lumped SPICE subcircuits. They were **not** obtained from a fully broadband, directly coupled five-port EM model.

| Quantity | Simulated result | Notes |
|---|---:|---|
| Oscillation frequency | 9.66–11.07 GHz | Across the eight switched-capacitor bands and continuous varactor tuning |
| Tuning range | 13.57% | Adjacent bands overlapped in the simulated sweep |
| DC power | 7.29–7.52 mW | Depends on tuning band; approximately 7.44 mW at the nominal mid-band point |
| Buffered single-ended output power | −12.3 to −13.6 dBm | The small output buffer limits delivered power |
| Nominal mid-band frequency | 10.279 GHz | At the stated mid-band tuning condition |

These are **pre-layout simulation results**, not silicon measurements. The comparison with the reference paper is useful as a design benchmark, but it is not a like-for-like performance comparison: the output stages and delivered output power differ, and this design has not been laid out or extracted.

### Tail-filter experiment

At the nominal mid-band point, the simulated single-ended second harmonic was approximately −43.9 dBc with the EM-derived tail network, compared with approximately −16.0 dBc in the no-tail-filter case. This suggests that the network affects the single-ended second-harmonic content in the simulated circuit.

The result is specific to the current circuit and passive macro-models. It does not establish complete Class-F23 waveform shaping, and the differential second-harmonic result did not show the same improvement. The tail spiral's EM geometry also needs correction before treating its extracted values as final.

### Cross-simulator check

I compared an HBT-core configuration with the transformer and tail passive models in ngspice and Xyce, using a fixed secondary tuning capacitor rather than the full MOS tuning bank. The two simulators produced oscillation frequencies of approximately 10.436 GHz and 10.427 GHz, respectively.

This was a limited cross-check of the HBT-plus-passive configuration. It does not mean that the complete design runs identically in both simulators: the PDK MOS and varactor models caused separate compatibility problems in Xyce.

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

## 3D EM exploration and model limitations

The transformer and tail spiral were modelled with openEMS. Unlike a turnkey multiport HFSS workflow, the openEMS work required individual port excitations and separate post-processing to assemble the multiport data. The resulting Touchstone files and geometry views were then used to build and inspect the circuit-level passive models.

The EM work also revealed defects in the initial geometries:

**Transformer ground-return asymmetry.** The initial transformer model did not have a symmetric ground-return frame. The extracted multiport data showed port asymmetry, and the common-mode response contained an unexpected resonance around 14 GHz when the centre-tap port was grounded. The geometry needs to be made symmetric and re-simulated before using those common-mode results as a design reference.

**Tail spiral ground plane.** The initial tail-spiral model placed a solid PEC sheet underneath the spiral. This altered the inductance through induced image currents and did not represent the intended substrate and shielding arrangement. The ground structure needs to be revised, then the spiral re-extracted.

**Narrowband passive fitting.** The transformer Touchstone data was reduced to a frequency-independent lumped R-L-coupling model fitted around 10.25 GHz. The model omits important broadband effects, including interwinding and substrate capacitances. Its accuracy degrades away from the fitting frequency, so predictions around the second and third harmonics are less reliable than the fundamental-frequency result suggests.

These findings are documented because they are part of the engineering outcome: the EM models were useful for exploration, but the first extracted structures were not ready to be treated as final layout passives.

## What is complete and what is not

### Completed

- Developed the pre-layout cross-coupled SiGe HBT VCO architecture and transistor-level simulation decks.
- Integrated IHP SG13G2 HBT, MOS switch and varactor models in ngspice.
- Simulated continuous tuning across eight switched-capacitor bands.
- Explored the transformer and tail spiral in 3D openEMS models and generated Touchstone data.
- Built lumped SPICE passive models for transient circuit simulation.
- Cross-checked a reduced HBT-plus-passives configuration between ngspice and Xyce.
- Investigated and documented device-model, simulator, EM-geometry and macro-model limitations.

### Not completed

- No physical layout of this IHP SG13G2 transformer VCO was created.
- DRC, LVS and parasitic extraction were not run.
- The transformer and tail-spiral EM geometries have known issues and need to be corrected and re-extracted.
- The current transformer macro-model is not a broadband model of the complete EM structure.
- No authoritative autonomous-oscillator phase-noise result was obtained. The available ngspice and Xyce workflows did not provide a validated PSS/PNOISE or harmonic-balance periodic-noise path for this design.
- No verified phase-noise figure, oscillator FoM or FoM-with-tuning-range is claimed.

A Python impulse-injection experiment was also explored on an ideal-switch version of the circuit. It was not a validated cyclostationary phase-noise analysis and is not presented as a phase-noise result.

## Possible next steps

The main work needed to take this beyond the current pre-layout stage is:

1. Correct the transformer ground-return geometry and the tail-spiral ground/shield geometry, then rerun the openEMS simulations.
2. Replace the narrowband transformer fit with a passive, broadband model suitable for the fundamental and relevant harmonics.
3. Clean up the PDK include structure and make the simulation setup reproducible without machine-specific paths.
4. Complete a physical layout, run DRC and LVS, and extract parasitics for circuit re-simulation.
5. Use a suitable autonomous-oscillator PSS/PNOISE or harmonic-balance periodic-noise tool to obtain an authoritative phase-noise result.

## Repository contents

The repository is organized into dedicated folders for circuit decks, device-model support files, 3D EM assets, and result summaries:

- `netlists/allem_mid.cir`, `netlists/allem_bot.cir`, `netlists/allem_top.cir`, `netlists/allem_load25.cir`, `netlists/allem_load100.cir` — real-PDK VCO transient decks (`netlists/.spiceinit` for `ngspice`).
- `results/all_em_verified_results.json` — corner-run summary results.
- `netlists/vco_f23_ngspice.cir`, `netlists/test_xyce_nx4.cir` — earlier lumped and cross-simulator decks.
- `em/xfmr6.py`, `em/x185_model.xml`, `em/x185_5port.s5p`, `em/xfmr_x185.sub` — transformer EM model, Touchstone data and SPICE representation.
- `em/tail_spiral_em.py`, `em/tail_spiral_model.xml`, `em/tail_spiral.s2p`, `em/tail_spiral.sub` — tail-spiral EM model, Touchstone data and SPICE representation.
- `em/assemble_5port.py`, `em/assemble_spiral.py`, `em/spiral_L.py` — Touchstone processing, passive-model assembly and analytical spiral-inductance estimate.
- `models/` — local IHP SG13G2 SPICE device-model libraries and parameter files.

The repository also preserves earlier GPDK045 NMOS VCO precursor material (`A08_CC_VCO_Cell.gds` and `README_old.md`) created with the earlier Cadence/HFSS workflow. That work was a precursor and is **not** the physical layout of the IHP SG13G2 transformer-coupled design described here; the IHP design itself has no GDS layout in this repository.

## Reference design

Ö. Özkan et al., “A Low Phase Noise Cross-Coupled VCO for X-Band Applications in 0.13 µm SiGe BiCMOS Technology,” IEEE MWSCAS, 2024.

The paper was used as a technology and architecture reference. The results in this repository are pre-layout simulations and should not be interpreted as a direct reproduction of the paper's measured performance.
