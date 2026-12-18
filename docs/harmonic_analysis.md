# Harmonic analysis

In the first version, the buffered output looked much worse in a single-ended measurement than the differential tank waveform suggested. I checked several nodes instead of relying on the output FFT alone. That helped separate distortion from the HBT pair, the coupled tank and the buffer.

There are results from more than one circuit revision in this file. The first tables describe the earlier direct-coupled core and HBT output buffer (`f0` around 10.28 GHz). The later sections describe the Class-C / NMOS-buffer version, and the final section gives the current results with the symmetric broadband transformer and corrected tail spiral (`Cpri = 485 fF`, `Ctail = 62 fF`, `Ccb = 18 fF`). These values should not be compared as if they came from one unchanged netlist.

## FFT setup

The ngspice transient output uses adaptive time steps. In these runs the spacing varied roughly from 0.03 ps to 1.0 ps, so taking an FFT directly on the saved points would give the samples unequal weight. I resampled the transient waveforms onto a uniform grid and used an integer number of oscillator cycles. The main analysis used 4096 samples over 18–21 cycles in the 33–35 ns steady-state window. In the latest post-processing flow I used 16 exact cycles for the comparison runs.

I checked the primary and secondary single-ended nodes, their differential voltages, the buffer output and the HBT collector current. This matters because even-order terms can appear strongly in a single-ended waveform and cancel in a differential measurement.

## First circuit

These measurements are from the earlier circuit, before I added the Class-C base divider and changed to the NMOS differential buffer. The transformer used the first lumped model and the tail spiral still had the solid PEC sheet beneath it. The old run labels are kept here for reference; the `netlists/allem_*.cir` files in the repository now refer to the later circuit.

| Deck | `f0` (GHz) | Primary SE H2 / H3 (dBc) | Primary diff H3 (dBc) | Secondary SE H2 / H3 (dBc) | Secondary diff H3 (dBc) | Buffer SE H2 / H3 (dBc) | Buffer diff H2 / H3 (dBc) | HBT collector-current H2 / H3 (dBc) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `allem_mid` | 10.2798 | −44.2 / −32.2 | −32.2 | −37.3 / −26.8 | −26.9 | −11.8 / −33.7 | −54.9 / −33.7 | −12.7 / −8.9 |
| `allem_top` | 11.0685 | −32.1 / −39.8 | −40.0 | −28.7 / −28.9 | −29.0 | −10.5 / −31.3 | −49.4 / −31.2 | −8.8 / −8.8 |
| `allem_bot` | 9.6629 | −31.6 / −28.8 | −28.8 | −27.6 / −27.3 | −27.3 | −13.6 / −29.9 | −87.3 / −29.9 | −17.2 / −9.3 |
| `allem_load25` | 10.2816 | −44.7 / −32.2 | −32.2 | −37.7 / −26.8 | −26.9 | −11.7 / −34.0 | −54.8 / −34.0 | −12.7 / −8.9 |
| `allem_load100` | 10.2761 | −43.1 / −32.2 | −32.2 | −36.5 / −26.8 | −26.8 | −12.1 / −33.1 | −55.1 / −33.1 | −12.7 / −8.9 |

The buffer's single-ended second harmonic was the obvious problem in the first version. At mid-band it was −11.8 dBc, even though the differential buffer H2 was −54.9 dBc. The two output branches carried much of the second harmonic in common mode, so subtracting the outputs hid it. That would be fine if the next stage only ever saw an ideal differential signal, but it is not a good reason to ignore a large single-ended component.

The tank had a different problem. Its third harmonic was much stronger than I expected from a single-LC estimate, especially at the low end of the tuning range. Replacing the real secondary varactor and switch devices with linear capacitors changed the primary differential H3 by less than 0.6 dB. That test made the tuning devices look like a minor contributor to the third harmonic.

### Ablation test

| Case | Secondary-side model | `f0` (GHz) | Primary swing (Vpp) | Primary SE H2 (dBc) | Primary diff H3 (dBc) | Secondary diff H3 (dBc) | Buffer SE H2 (dBc) | HBT collector H3 (dBc) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `A0` | Real PDK varactor and switches | 10.2798 | 1.170 | −44.2 | −32.2 | −26.9 | −11.8 | −8.9 |
| `A1` | Linear varactor, real NMOS switches | 10.2844 | 1.193 | −37.9 | −32.3 | −26.5 | −11.6 | −8.9 |
| `A2` | Linear capacitor replacing secondary tuning devices | 10.0651 | 1.212 | −22.0 | −32.8 | −28.5 | −9.4 | −11.3 |

This does not prove the tuning devices have no effect on any spectral component. It only shows that, in these tests, they do not explain the large differential H3 or the single-ended buffer H2.

## Third harmonic from the HBT core

A useful first approximation for the cross-coupled pair is to treat it as a differential pair driven by the tank voltage

\[
v_d(t)=V_1\cos(\omega_0t).
\]

Ignoring base resistance, charge storage and other parasitics, the two collector currents can be written as

\[
i_{c1}(t)=\frac{I_{\mathrm{tail}}(t)}{1+e^{-v_d(t)/V_T}},\qquad
 i_{c2}(t)=\frac{I_{\mathrm{tail}}(t)}{1+e^{+v_d(t)/V_T}},
\]

so that

\[
i_{\mathrm{diff}}(t)=I_{\mathrm{tail}}(t)\tanh\!\left(\frac{v_d(t)}{2V_T}\right).
\]

The normalized drive is \(\xi=V_1/(2V_T)\). At 27 °C, \(V_T\) is about 25.85 mV. For the earlier mid-band run, \(V_1=0.598\) V, giving \(\xi\approx11.6\); it reached about 13 at the high band. The transition between the two current states is therefore fairly sharp. In the limiting case the differential current approaches a square wave,

\[
i_{\mathrm{sq}}(t)=\frac{4I_{\mathrm{tail}}}{\pi}
\sum_{n=1,3,5,\ldots}\frac{(-1)^{(n-1)/2}}{n}
\cos(n\omega_0t),
\]

which has

\[
\left|\frac{I_3}{I_1}\right|=\frac{1}{3}=-9.54\ \mathrm{dBc}.
\]

The simulated collector-current H3 was around −8.8 to −9.3 dBc in the earlier circuit. The difference from the ideal square-wave estimate is small, but the collector current also showed negative excursions, from −1.08 mA to −1.59 mA depending on band.

There were two effects worth checking. First, the collector and base move in opposite directions, so the nonlinear base-collector capacitance contributes displacement current. During the off half-cycle this can pull current back through the collector. Second, the tail current is not perfectly constant. A ripple at twice the oscillation frequency mixes with the fundamental component:

\[
I_{2t}\cos(2\omega_0t+\phi_t)\cos(\omega_0t)
=\frac{I_{2t}}{2}\cos(3\omega_0t+\phi_t)
+\frac{I_{2t}}{2}\cos(\omega_0t+\phi_t).
\]

That gives another path for third-harmonic current.

### The transformer upper mode

The stacked transformer does not behave like one inductor. With primary and secondary capacitances, the lossless two-tank approximation has two resonant modes. Using differential inductances \(L_1\), \(L_2\), coupling \(k\), and tank capacitances \(C_1\), \(C_2\), the admittance matrix is

\[
\mathbf{Y}(s)=\begin{bmatrix}
sC_1+\dfrac{1}{sL_1(1-k^2)} & -\dfrac{k}{s(1-k^2)\sqrt{L_1L_2}}\\[8pt]
-\dfrac{k}{s(1-k^2)\sqrt{L_1L_2}} & sC_2+\dfrac{1}{sL_2(1-k^2)}
\end{bmatrix}.
\]

Setting the determinant to zero gives

\[
(1-k^2)L_1L_2C_1C_2s^4+(L_1C_1+L_2C_2)s^2+1=0.
\]

Let \(X=L_2C_2/(L_1C_1)\). The two resonant frequencies are

\[
\omega_{1,2}^2=
\frac{1+X\mp\sqrt{(1+X)^2-4(1-k^2)X}}
{2(1-k^2)L_1C_1}.
\]

The ratio of the two modes depends on \(k\) and \(X\). When the two tanks are tuned to similar values, \(X\approx1\), and

\[
\frac{\omega_2}{\omega_1}\approx\sqrt{\frac{1+k}{1-k}}.
\]

For coupling around 0.79–0.80, that ratio is close to three. So the upper transformer mode can sit near the third harmonic. A single-LC tank with Q around 12 would give roughly

\[
\left|\frac{Z(3\omega_0)}{Z(\omega_0)}\right|
\approx\frac{1}{\sqrt{1+Q^2(3-1/3)^2}}
\approx -30.1\ \mathrm{dB}.
\]

Combining that with the square-wave current ratio gives a rough −39.6 dBc estimate for the third-harmonic tank voltage. The coupled tank can be much less attenuating when its upper mode approaches `3f0`.

For the earlier lumped transformer model, the calculated upper mode was about 28.33 GHz at the bottom band, 31.36 GHz in the middle and 36.40 GHz at the top. In the bottom band, the third harmonic was at 28.99 GHz, close to the upper mode; the primary differential H3 was −28.8 dBc. At the top band, the upper mode moved above `3f0`, reducing primary H3 to −40.0 dBc, but the secondary transfer remained high. These calculations use the earlier transformer extraction and are diagnostic, not the final broadband model's complete nonlinear response.

The simplified secondary-to-primary transfer relation is

\[
\frac{V_{\mathrm{sec}}(j\omega)}{V_{\mathrm{pri}}(j\omega)}
=\frac{k\sqrt{L_2/L_1}}
{1-\omega^2(1-k^2)L_2C_2}.
\]

It helps explain why a third harmonic that is moderate on the primary can still be visible on the secondary. It is a lossless approximation; the actual extracted network and the SPICE subcircuit include losses and additional frequency dependence.

## Second harmonic in the first buffer

The first output buffer used two HBTs with separate 82 Ω emitter resistors and no shared tail impedance. The secondary swing was large enough that the negative half-cycle pushed each device towards cutoff. The output current then became asymmetric over a cycle, which generated a strong even harmonic in each single-ended output.

For a smaller signal, expanding the emitter-degenerated device current gives a second-harmonic estimate

\[
\mathrm{HD}_2\approx\frac{A}{4V_T(1+g_mR_e)^2}.
\]

That estimate is not enough once the device starts cutting off. A simple clipped conduction model gives

\[
i_c(\theta)\approx
\begin{cases}
I_{\mathrm{pk}}\dfrac{\cos\theta-\cos\theta_c}{1-\cos\theta_c},&|\theta|\leq\theta_c,\\
0,&|\theta|>\theta_c,
\end{cases}
\]

and

\[
\frac{I_2}{I_1}=
\frac{\frac{2}{3}\sin^3\theta_c}
{\theta_c-\sin\theta_c\cos\theta_c}.
\]

For a conduction half-angle around 115–125 degrees, the predicted second harmonic is in the same range as the simulated −12.4 to −11.1 dBc. This is consistent with the −11.8 dBc single-ended H2 in the earlier middle-band run.

The second harmonic appeared mainly in common mode. The differential output cancelled much of it, which is why the early `buf_outp` trace looked considerably worse than `vdiff_buf`. The later shared-tail NMOS differential buffer was selected partly to make the single-ended waveform less dependent on that cancellation.

## Tail-trap response across the band

The switching pair also produces an even-harmonic component in the shared emitter current. A simplified expression is

\[
i_{\mathrm{cm}}(t)\approx I_{\mathrm{tail}}+
I_{2,\mathrm{cm}}\cos(2\omega_0t)+\cdots.
\]

The tail network is intended to present a high impedance near `2f0`, so that this common-mode current does not create a large second-harmonic voltage through the tank. In the first model the spiral was 270.6 pH with Q about 13.7, and the `185 fF` capacitor placed the trap peak around 21.1 GHz. Its approximate 3 dB bandwidth was only 1.5 GHz, while `2f0` moved over about 2.8 GHz across the earlier 9.66–11.07 GHz tuning range.

| Earlier band | `2f0` (GHz) | Lumped-model tail impedance | EM-data tail impedance | Primary SE H2 | Secondary SE H2 |
|---|---:|---:|---:|---:|---:|
| Bottom (`111`) | 19.326 | 180.2 Ω, +63.5° | 132.4 Ω | −31.6 dBc | −27.6 dBc |
| Middle (`100`) | 20.560 | 393.3 Ω, +33.1° | 274.1 Ω | −44.2 dBc | −37.3 dBc |
| Top (`000`) | 22.137 | 303.2 Ω, −57.2° | 426.8 Ω | −32.1 dBc | −28.7 dBc |

The impedance and its phase changed across the tuning range. At the top band the tail path became capacitive in this model, and the measured primary single-ended H2 got worse. Shorting the tail trap in the same diagnostic deck made primary H2 worse still, reaching −16.0 dBc.

The old trap values are not the values in the current circuit. The final unshielded spiral extraction is 534.4 pH at 20.45 GHz, and the current design uses `Ctail = 62 fF`. The details of why the inductance changed are in [`technical_details.md`](technical_details.md).

## Other changes I tried

Before settling on the no-extra-coil version, I tried several possible fixes in ngspice. The table is from the earlier circuit and should be read as a set of experiments, not as competing results from the latest `allem_*.cir` decks.

| Test | Main change | `f0` (GHz) | `PDC` (mW) | Main result | Cost or issue |
|---|---|---:|---:|---|---|
| `F1g` | Added output balun and a `3f0` shunt notch | 10.3022 | 7.53 | Output H2 −62.9 dBc; output power −9.6 dBm | Added passive area; changes the intended harmonic shaping |
| `F4` | Primary series-LC shunt at `3f0` | 10.2916 | 7.53 | Primary diff H3 −45.8 dBc; secondary diff H3 −40.6 dBc | Shorts the third harmonic that the Class-F3 waveform uses |
| `F1d` | Differential LC buffer tank | 10.2799 | 7.64 | Buffer diff H2/H3 −63.4/−47.7 dBc | Added buffer inductors |
| `F1f` | Shared `2f0` buffer-tail trap and differential LC load | 10.2762 | 7.85 | Buffer SE H2 −26.3 dBc | More passive area and more power |
| `F3` | Changed primary/secondary capacitance ratio | 9.7495 | 7.31 | Primary diff H3 −39.3 dBc | Changes tuning behaviour and output transfer |
| `F7` | 120/60 fF Class-C capacitive base tap | 10.4439 | 7.35 | HBT collector H3 −13.0 dBc; power reduced | Less startup margin unless bias is considered |
| `F5` | Retuned tail capacitor to 195 fF | 10.2903 | 7.63 | Primary SE H2 −45.6 dBc | Narrowband improvement; not enough across all bands |
| `F6` | 5 Ω core emitter degeneration | 10.2684 | 7.56 | Primary diff H3 improved by only 0.4 dB | Adds resistor noise for little benefit |

I did not choose the output balun or the LC buffer solutions. They improved particular output measurements, but added passive area. The `3f0` notch also raised a more basic question: the third harmonic is part of the intended Class-F3 waveform, so removing it from the tank may improve the measured spectrum while changing the oscillator's harmonic shaping. Without a verified phase-noise analysis, I could not claim that this was an overall oscillator improvement.

The version that followed used a 100 fF / 55 fF capacitive base divider, a shared-tail source-degenerated NMOS differential buffer and a retuned tail network. On the earlier passive models, this reduced the mid-band buffer single-ended THD from 25.88% to 7.27% and improved the primary single-ended H2 from −44.2 to −57.20 dBc. That intermediate circuit used `Cpri = 410 fF`, `Ctail = 165 fF` and `Ccb = 42 fF`. Those are not the values used by the current symmetric broadband runs.

## Current passive models

The later EM work changed both passive models. The transformer is now the symmetric five-port extraction fitted over 0.5–35 GHz, and the tail spiral has no metal directly below its turns. The circuit was re-centred at `Cpri = 485 fF`, `Ctail = 62 fF` and `Ccb = 18 fF`.

At the nominal point (`allem_mid`, bank `100`, `Vtune = 0.6 V`), the current harmonic results are:

| Measurement | Result |
|---|---:|
| Primary SE H2 / H3 | −43.99 / −41.04 dBc |
| Primary differential H3 | −41.01 dBc |
| Secondary SE H2 / H3 | −42.23 / −32.69 dBc |
| Secondary differential H3 | −32.74 dBc |
| Buffer SE H2 / H3 | −21.45 / −31.50 dBc |
| Buffer SE THD | 8.89% |
| Buffer differential THD | 2.67% |

The latest 40-point sweep gives the following ranges:

- Primary single-ended H2: −54.19 to −40.30 dBc.
- Primary differential H3: −67.77 to −35.83 dBc.
- Secondary differential H3: −37.51 to −30.22 dBc.
- Buffer single-ended THD: 7.56% to 9.82%.

The 5-deck harmonic values and the tuning/thermal checks are collected in [`verification.md`](verification.md). The FFT and diagnostic experiments above explain where the original distortion came from; they should not be used as substitute values for the latest circuit.
