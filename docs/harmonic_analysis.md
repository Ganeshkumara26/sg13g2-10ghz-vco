# Deep Analysis of 2nd and 3rd Harmonics, Mathematical Derivations, and Mitigation Trade-offs

**Scope:** Quantitative harmonic audit of the 10 GHz Class-F23 SiGe HBT VCO (`netlists/allem_*.cir`, `em/xfmr_x185.sub`, `em/x185_5port.s5p`, `em/tail_spiral.sub`, `em/tail_spiral.s2p`), mathematical derivations of every dominant 2nd- and 3rd-harmonic mechanism, and SPICE-verified mitigation options with quantitative design trade-offs.

---

## 1. Observed Multi-Node Harmonic Spectrum (Uniform-Grid Integer-Cycle FFT)

Evaluating harmonics accurately in `ngspice` requires resampling the variable-timestep transient output ($\Delta t \approx 0.03\text{–}1.0\text{ ps}$) onto a uniform grid over an exact integer number of oscillation cycles (`N = 4096` points over 18–21 cycles in the 33–35 ns window). Doing so reveals four distinct harmonic signatures across the circuit:

| Deck / Condition | $f_0$ (GHz) | `outp` (Pri SE) $H_2 / H_3$ (dBc) | `vdiff_pri` $H_2 / H_3$ (dBc) | `secp` (Sec SE) $H_2 / H_3$ (dBc) | `vdiff_sec` $H_2 / H_3$ (dBc) | `buf_outp` (Buf SE) $H_2 / H_3$ (dBc) | `vdiff_buf` $H_2 / H_3$ (dBc) | `I(Vc1)` $H_2 / H_3$ (dBc) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`allem_mid` (Band `100`, 50 Ω)** | `10.2798` | `-44.2 / -32.2` | `-70.9 / -32.2` | `-37.3 / -26.8` | `-66.6 / -26.9` | **`-11.8` / `-33.7`** | `-54.9 / -33.7` | `-12.7 / -8.9` |
| **`allem_top` (Band `000`, 50 Ω)** | `11.0685` | **`-32.1` / `-39.8`** | `-66.6 / -40.0` | `-28.7 / -28.9` | `-62.7 / -29.0` | **`-10.5` / `-31.3`** | `-49.4 / -31.2` | `-8.8 / -8.8` |
| **`allem_bot` (Band `111`, 50 Ω)** | `9.6629` | **`-31.6` / `-28.8`** | `-92.8 / -28.8` | `-27.6 / -27.3` | `-94.2 / -27.3` | **`-13.6` / `-29.9`** | `-87.3 / -29.9` | `-17.2 / -9.3` |
| **`allem_load25` (Band `100`, 25 Ω)** | `10.2816` | `-44.7 / -32.2` | `-71.0 / -32.2` | `-37.7 / -26.8` | `-66.6 / -26.9` | `-11.7 / -34.0` | `-54.8 / -34.0` | `-12.7 / -8.9` |
| **`allem_load100` (Band `100`, 100 Ω)** | `10.2761` | `-43.1 / -32.2` | `-70.9 / -32.2` | `-36.5 / -26.8` | `-66.6 / -26.8` | `-12.1 / -33.1` | `-55.1 / -33.1` | `-12.7 / -8.9` |

Key device-level extrema recorded over the same steady-state window:

| Corner | `Vbe1` min/max (V) | `Vbc1` min/max (V) | `Ic1` min/max (mA) | `V(tail)` min/max (V) | `V(tail)` $2f_0$ amp (mV) | Buffer SE THD | Pri / Sec Diff THD |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`allem_top` (`11.07 GHz`)** | `0.140 / 0.844` | `-0.669 / +0.669` | `-1.59 / +6.47` | `0.454 / 0.706` | `123.9` | `30.22%` | `1.20% / 3.58%` |
| **`allem_mid` (`10.28 GHz`)** | `0.224 / 0.839` | `-0.585 / +0.585` | `-1.34 / +5.91` | `0.438 / 0.676` | `115.9` | `25.88%` | `2.56% / 4.54%` |
| **`allem_bot` (`9.66 GHz`)** | `0.306 / 0.834` | `-0.503 / +0.503` | `-1.08 / +5.31` | `0.428 / 0.642` | `103.4` | `21.24%` | `3.72% / 4.32%` |

### Component-Isolation Ablation (`ngspice`, Band `100`)

Replacing PDK nonlinear tuning elements on the secondary side isolates where the harmonics actually originate:

| Case | $f_0$ (GHz) | `Vpp_pri` (V) | `PriSE H2` (dBc) | `PriDiff H3` (dBc) | `SecDiff H3` (dBc) | `BufSE H2` (dBc) | `Ic1 H3` (dBc) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`A0` Real PDK Baseline** | `10.2798` | `1.170` | `-44.2` | `-32.2` | `-26.9` | `-11.8` | `-8.9` |
| **`A1` Linear Varactor (`54.4 fF`, real NMOS switches)** | `10.2844` | `1.193` | `-37.9` | `-32.3` | `-26.5` | `-11.6` | `-8.9` |
| **`A2` All-Linear Sec (`278 fF`, ideal cap)** | `10.0651` | `1.212` | `-22.0` | `-32.8` | `-28.5` | `-9.4` | `-11.3` |

**Immediate conclusion from `A0`–`A2`:** Replacing `sg13_hv_svaricap` and `sg13_lv_nmos` switches with completely linear capacitors changes `PriDiff H3` by at most `0.6 dB` (`-32.2 → -32.8 dBc`) and leaves `BufSE H2` at `-9.4` to `-11.8 dBc`. Therefore, the dominant harmonic sources are **(1) the hard-switched cross-coupled SiGe HBT core + transformer pole placement for `H3`**, **(2) the un-tailed common-emitter output buffer for single-ended `BufSE H2`**, and **(3) the narrowband tail-trap detuning + common-mode paths for band-edge `SE H2`**.

---

## 2. Mathematical Analysis & Derivations

### 2.1 Why 3rd Harmonic Is Strong (`SecDiff H3 = -26.9 dBc`, `PriDiff H3 = -28.8 to -32.2 dBc`)

Differential 3rd-harmonic voltage is the product of two mechanisms: high harmonic injection $I_3/I_1$ from the HBT core and elevated transformer tank impedance $|Z_{\text{diff}}(3\omega_0)|$ at $3f_0$.

#### (a) Exponential Core Hard-Commutation & Negative Collector Excursions ($I_3/I_1 \approx -8.9\text{ dBc}$)

In a cross-coupled bipolar differential pair driven by instantaneous differential tank voltage $v_d(t) = V_{\text{outp}}(t) - V_{\text{outn}}(t) = V_1 \cos(\omega_0 t)$, neglecting base resistance and storage delays, the collector currents follow:

$$i_{c1}(t) = \frac{I_{\text{tail}}(t)}{1 + e^{-v_d(t)/V_T}}, \qquad i_{c2}(t) = \frac{I_{\text{tail}}(t)}{1 + e^{+v_d(t)/V_T}}, \qquad i_{\text{diff}}(t) = i_{c1}(t) - i_{c2}(t) = I_{\text{tail}}(t)\tanh\!\left(\frac{v_d(t)}{2V_T}\right)$$

Defining the normalized drive parameter $\xi = V_1 / (2V_T)$:
- At `27°C`, $V_T = k_B T / q = 25.85\text{ mV}$.
- In `allem_mid`, $V_1 = 0.598\text{ V}$, giving **$\xi \approx 11.6$** (up to **$\xi \approx 13.0$** in `allem_top`).
- Because $\xi \gg 1$, the switching transition spans only $\Delta\phi \approx 4/\xi \approx 0.34\text{ rad}$ ($\approx 19^\circ$) out of $\pi$, turning $i_{\text{diff}}(t)$ into a near-ideal square wave of amplitude $I_{\text{tail}}$:

$$i_{\text{sq}}(t) = \frac{4 I_{\text{tail}}}{\pi}\sum_{n=1,3,5,\dots}^{\infty} \frac{(-1)^{(n-1)/2}}{n}\cos(n\omega_0 t)$$

Even for a purely constant $I_{\text{tail}}$, the square-wave 3rd-harmonic current fraction is:

$$\left|\frac{I_3}{I_1}\right|_{\text{sq}} = \frac{1}{3} \quad (-9.54\text{ dBc})$$

Two additional effects push measured `I(Vc1) H3` slightly higher (`-8.8` to `-9.3 dBc`) and create negative collector currents (`-1.08` to `-1.59 mA`):
1. **Base-collector displacement current $i_{C_{bc}}$:** Since collector and base move in antiphase ($v_{bc1} = v_{\text{outn}} - v_{\text{outp}} = -v_d$), $i_{C_{bc}} = -C_{bc}(v_{bc1})\frac{dv_d}{dt} \approx +\omega_0 C_{bc} V_1 \sin(\omega_0 t)$. During the off-half-cycle (`Vbe1 = 0.14–0.31 V`), nonlinear $C_{bc}$ charge redistribution pulls up to `-1.59 mA` backward out of the collector (`Band 000`).
2. **Quasi-saturation & tail $2f_0$ mixing:** At `Band 000`, $V_{BC,\max} = +0.669\text{ V}$ approaches forward B-C conduction, pinching the peak of $i_{c1}(t)$, while the `103–124 mV` $2f_0$ ripple $V_{\text{tail}}(t) \approx V_{2t}\cos(2\omega_0 t + \phi_t)$ modulates $i_{\text{tail}}(t) = I_0 + I_{2t}\cos(2\omega_0 t + \phi_t)$. Mixing $\pm 2\omega_0$ with $\pm\omega_0$ inside $\tanh(\cdot)$ contributes an additional $3\omega_0$ current sideband:

$$I_{\text{tail}}(t)\cos(\omega_0 t) \supset \frac{I_{2t}}{2}\cos(3\omega_0 t + \phi_t) + \frac{I_{2t}}{2}\cos(\omega_0 t + \phi_t)$$

#### (b) 4th-Order Transformer Tank Pole Alignment Near $3f_0$ ($\omega_2/\omega_1 \approx 3$)

For a 1:1 symmetric stacked transformer with primary/secondary differential inductances $L_1, L_2$, effective differential magnetic coupling $k = |M|/\sqrt{L_1 L_2}$, lossless approximation ($R \to 0$ first for pole locations), and differential capacitances $C_1$ (primary) and $C_2$ (secondary), the coupled nodal admittance determinant is:

$$\mathbf{Y}(s) = \begin{bmatrix} sC_1 + \dfrac{1}{s L_1(1-k^2)} & -\dfrac{k}{s(1-k^2)\sqrt{L_1 L_2}} \\[10pt] -\dfrac{k}{s(1-k^2)\sqrt{L_1 L_2}} & sC_2 + \dfrac{1}{s L_2(1-k^2)} \end{bmatrix}$$

Setting $\det\mathbf{Y}(s) = 0$ yields the biquadratic characteristic equation:

$$(1-k^2) L_1 L_2 C_1 C_2\, s^4 + (L_1 C_1 + L_2 C_2)\, s^2 + 1 = 0$$

Defining $X = \frac{L_2 C_2}{L_1 C_1}$, the two natural resonance frequencies $\omega_1 < \omega_2$ are:

$$\omega_{1,2}^2 = \frac{1 + X \mp \sqrt{(1+X)^2 - 4(1-k^2)X}}{2(1-k^2)L_1 C_1}$$

Hence the pole-frequency ratio $\omega_2 / \omega_1$ depends **only on $k$ and $X$**:

$$\left(\frac{\omega_2}{\omega_1}\right)^2 = \frac{1 + X + \sqrt{(1+X)^2 - 4(1-k^2)X}}{1 + X - \sqrt{(1+X)^2 - 4(1-k^2)X}}$$

At $X \approx 1$ (equal primary/secondary tank tuning), this simplifies to $\omega_2/\omega_1 = \sqrt{\frac{1+k}{1-k}}$; for $k \approx 0.790\text{–}0.80$, $\sqrt{(1+k)/(1-k)} \approx 2.92\text{–}3.00$, placing the second mode **directly near $3f_0$**. Moreover, the finite secondary-to-primary voltage transfer ratio at frequency $\omega$ (neglecting losses) is:

$$\frac{V_{\text{sec}}(j\omega)}{V_{\text{pri}}(j\omega)} = \frac{k\sqrt{L_2/L_1}}{1 - \omega^2 (1-k^2) L_2 C_2}$$

Evaluating the actual extracted network matrices (`em/xfmr_x185.sub`: $L_{\text{pri,diff}} = 360.88\text{ pH}$, $L_{\text{sec,diff}} = 362.32\text{ pH}$, $|k_{\text{diff}}| = 0.7899$; and `em/x185_5port.s5p` with CT AC-grounded) under the three corner capacitive loads (`Cpri = 415 fF`, `Csec = 200 / 315 / 455 fF`):

| Corner ($f_0$) | Model | Pole $\omega_1 / 2\pi$ (GHz) | Pole $\omega_2 / 2\pi$ (GHz) | Ratio $\omega_2/\omega_1$ | $\lvert Z_{\text{diff}}(3f_0) / Z_{\text{diff}}(f_0) \rvert$ | $\lvert V_{\text{sec}}/V_{\text{pri}} \rvert$ at $3f_0$ | Observed `vdiff_pri H3` / `vdiff_sec H3` |
|---|---|---:|---:|---:|---:|---:|---:|
| **Band `000` (`11.07 GHz`)** | `subckt` / `EM` | `11.19` / `10.99` | `36.40` / `36.81` | `3.25` / `3.35` | `-26.8 dB` / `-32.2 dB` | `2.71` / `3.80` (`+8.7..+11.6 dB`) | `-40.0 dBc` / `-29.0 dBc` |
| **Band `100` (`10.28 GHz`)** | `subckt` / `EM` | `10.38` / `10.18` | `31.36` / `31.96` | `3.02` / `3.14` | `-19.6 dB` / `-21.3 dB` | `1.15` / `1.45` (`+1.2..+3.2 dB`) | `-32.2 dBc` / `-26.9 dBc` |
| **Band `111` (`9.66 GHz`)** | `subckt` / `EM` | `9.58` / `9.37` | **`28.33` / `28.94`** | `2.96` / `3.09` | **`-16.4 dB` / `-15.0 dB`** | `0.69` / `0.85` | `-28.8 dBc` / `-27.3 dBc` |

Compare that against a **single-LC tank** with $Q \approx 12$, where:

$$\left|\frac{Z_{\text{LC}}(3\omega_0)}{Z_{\text{LC}}(\omega_0)}\right| = \frac{1}{\sqrt{1 + Q^2\!\left(3 - \frac{1}{3}\right)^2}} \approx \frac{3}{8Q} \approx -30.1\text{ dB} \implies V_3/V_1 \approx -9.5\text{ dB} - 30.1\text{ dB} = -39.6\text{ dBc}$$

- In **`Band 111`** ($3f_0 = 28.99\text{ GHz}$), $\omega_2 = 28.33\text{ GHz}$ sits almost directly on $3f_0$, lifting $|Z_{\text{diff}}(3f_0)/Z_{\text{diff}}(f_0)|$ by **+13.7 dB** over a single LC tank (`-16.4 dB` vs `-30.1 dB`), explaining why `vdiff_pri H3` climbs to **`-28.8 dBc`**.
- In **`Band 000`** ($3f_0 = 33.21\text{ GHz}$), small $C_{\text{sec}}$ pushes $\omega_2$ above $3f_0$ (`36.4 GHz`), so `vdiff_pri H3` drops to `-40.0 dBc`, **yet the denominator $1 - \omega^2(1-k^2)L_2 C_2$ approaches zero near $\omega \approx 1/\sqrt{(1-k^2)L_2 C_2}$**, boosting secondary voltage transfer $|V_{\text{sec}}/V_{\text{pri}}|$ to **`2.71×` (`+8.66 dB`)** and keeping `vdiff_sec H3` at **`-29.0 dBc`**.

---

### 2.2 Why 2nd Harmonic Is High at `buf_outp` (`-10.5 to -13.6 dBc`) and at Tank Band Edges (`-31.6 dBc`)

#### (a) Uncoupled Common-Emitter Buffer Class-AB Rectification

In `netlists/allem_*.cir`, the buffer transistors `XQb1` and `XQb2` (`Nx=1`) each have their emitter degenerated individually to ground (`Reb1 = Reb2 = 82 Ω`) with **zero shared common-mode tail impedance**. Each base is AC-coupled via `Ccb = 80 fF` from `secp`/`secn` ($\pm 272\text{ mV}$ peak) around `V(br) ≈ 0.85 V`, establishing $I_Q \approx 1.07\text{ mA}$ (`V_dc,buf = 1146.5 mV`, $I_Q R_e \approx 88\text{ mV}$, $g_m \approx 41.4\text{ mS}$, $g_m R_e \approx 3.4$).

For small/moderate signal amplitude $A$ at the base ($v_{\text{in}} = A\cos\omega_0 t$), inverting $v_{\text{in}} = \Delta i_c R_e + V_T \ln(1 + \Delta i_c/I_Q)$ by Lagrange inversion to second order gives:

$$i_c(v_{\text{in}}) = I_Q + \frac{g_m}{1 + g_m R_e} v_{\text{in}} + \frac{g_m}{2V_T(1 + g_m R_e)^3} v_{\text{in}}^2 + \dots$$

Taking the second-harmonic amplitude ratio $G_2 A^2 / (2 G_1 A)$ yields the closed-form weak-nonlinearity estimate:

$$\text{HD}_2^{\text{small}} \approx \frac{A}{4 V_T (1 + g_m R_e)^2}$$

Wait — why does `buf_outp` actually hit **$-11.8\text{ dBc}$ ($25.7\%$)** rather than $\sim 8\%$? Because once the negative input swing exceeds the small-signal bias margin $I_Q R_e + 2V_T \approx 140\text{ mV}$, `XQb1` enters **cutoff during the negative half-cycle** (Class-AB rectification with conduction angle $2\theta_c < 2\pi$):

$$i_c(\theta) \approx \begin{cases} I_{\text{pk}}\dfrac{\cos\theta - \cos\theta_c}{1 - \cos\theta_c}, & |\theta| \le \theta_c \\ 0, & |\theta| > \theta_c \end{cases} \implies \frac{I_2}{I_1} = \frac{\frac{2}{3}\sin^3\theta_c}{\theta_c - \sin\theta_c\cos\theta_c}$$

- In the Class-B limit ($\theta_c = \pi/2$), $I_2/I_1 = \frac{4}{3\pi} = 0.4244$ (**`-7.44 dBc`**).
- With partial conduction angle $\theta_c \approx 115^\circ\text{–}125^\circ$, the formula predicts $I_2/I_1 \approx 0.24\text{–}0.28$ (**`-12.4` to `-11.1 dBc`**), matching the measured **`buf_outp H2 = -11.8 dBc`** (`Band 100`) and **`-10.5 dBc`** (`Band 000`).
- Because this 2nd harmonic is **strictly in-phase (common-mode)** between `buf_outp` and `buf_outn`, differential readout `vdiff_buf = buf_outp - buf_outn` cancels it down to **`-49.4` to `-87.3 dBc`**, leaving any single-ended probe (`buf_outp` without a balun) exposed to `21–30%` THD.

#### (b) Narrowband Class-F2 Tail-Trap Bandwidth vs. 13.6% VCO Tuning Span

When the core pair `(XQ1, XQ2)` switches, the shared emitter current has full-wave-rectified even harmonics dominated by $2\omega_0$:

$$i_{\text{cm}}(t) = i_{c1}(t) + i_{c2}(t) \approx I_{\text{tail}} + I_{2,\text{cm}}\cos(2\omega_0 t) + \dots, \qquad I_{2,\text{cm}} \sim 0.4\text{–}0.9\text{ mA}$$

To block $I_{2,\text{cm}}$ from generating $2f_0$ voltage across the single-ended primary and secondary windings (which look like common-mode inductance $L_{\text{cm}} = \frac{1}{2}L_{\text{half}}(1 + k_{\text{self}}) \approx 500\text{–}501\text{ pH}$, i.e., $Z_{\text{cm}}(2f_0) \approx j\,65\text{ }\Omega$), `em/tail_spiral.sub` ($L_{\text{tail}} = 270.6\text{ pH}$, $R_s = 2.53\text{ }\Omega$, $C_{\text{sub}1,2} = 25.0\text{ fF}$) is resonated in parallel with $C_{tl} = 185\text{ fF}$ (and bypassed at `tsrc` by `Cbyp + Cts = 2.15 pF`):

$$f_{\text{trap}} = \frac{1}{2\pi\sqrt{L_{\text{tail}}(C_{tl} + C_{\text{sub}1})}} = \frac{1}{2\pi\sqrt{270.6\text{ pH} \cdot 210.0\text{ fF}}} = 21.11\text{ GHz} \quad (Z_{\text{peak}} = 495.5\text{ }\Omega\text{ at }21.04\text{ GHz},\; Q_{\text{tail}} \approx 13.7)$$

The parallel trap's 3-dB selectivity bandwidth is:

$$\Delta f_{3\text{dB}} = \frac{f_{\text{trap}}}{Q_{\text{tail}}} \approx \frac{21.0\text{ GHz}}{13.7} \approx 1.53\text{ GHz}$$

Across the `13.56%` VCO tuning span (`9.66–11.07 GHz`), the 2nd harmonic sweeps **`2.81 GHz`** (`19.33–22.14 GHz`), nearly **twice** the trap's 3-dB bandwidth:

| Band | $2f_0$ (GHz) | Subckt $\lvert Z_{\text{tail}}(2f_0) \rvert$ ($\Omega$, phase) | `tail_spiral.s2p` $\lvert Z_{\text{tail}}(2f_0) \rvert$ ($\Omega$) | Observed `outp SE H2` | Observed `secp SE H2` |
|---|---:|---:|---:|---:|---:|
| **`111` (Bot)** | `19.326` | `180.2 Ω (+63.5°)` | `132.4 Ω` | `-31.6 dBc` | `-27.6 dBc` |
| **`100` (Mid)** | `20.560` | `393.3 Ω (+33.1°)` | `274.1 Ω` | **`-44.2 dBc`** | **`-37.3 dBc`** |
| **`000` (Top)** | `22.137` | `303.2 Ω (-57.2°)` | `426.8 Ω` | `-32.1 dBc` | `-28.7 dBc` |

At the top band (`11.07 GHz`), `I(Vc1)` $H_2$ also jumps from `-17.2 dBc` (bot) to `-8.8 dBc` (`0.95 mA` vs `0.35 mA`) due to deeper $V_{BC} = +0.669\text{ V}$ asymmetric clipping, while `Ztail` shifts `-57.2°` capacitive, degrading `outp SE H2` by `+12.1 dB`. Without any tail trap (`Rshort = 0.01 Ω`), `outp SE H2` degrades all the way to **`-16.0 dBc`**.

Additionally, two **modeling approximations** in the current deck distort harmonic accuracy away from $f_0$:
1. **`em/xfmr_x185.sub` omits interwinding ($C_{ps}$) and substrate ($C_{\text{sub}}$) capacitances**, producing `4-port S RMS error` vs `em/x185_5port.s5p` of `0.0976` (`10.18 GHz`), rising to **`0.2122` (`20.47 GHz`)** and **`0.3490` (`30.75 GHz`)**.
2. **`em/x185_5port.s5p` has an asymmetric ground return** (`x = -137.5..-127.5 µm` left-only strip) that injects up to `0.1897` port mismatch (`|S44-S55|`) and a spurious **`~14.2 GHz` common-mode loop resonance** when Port 3 is grounded, while `em/tail_spiral.s2p` has an unslotted PEC sheet under the spiral that lowers inductance from `480 pH` (`spiral_L.py`) to `270.6 pH`.

---

## 3. SPICE-Verified Mitigation Options & Engineering Trade-offs

All seven mitigation options below were tested directly in `ngspice` on the real-PDK `allem_mid` (`Band 100`) circuit (`A0` baseline: $f_0 = 10.2798\text{ GHz}$, $V_{\text{pp,pri}} = 1.170\text{ V}$, $P_{\text{DC}} = 7.65\text{ mW}$, $P_{\text{out,se}} = -12.5\text{ dBm}$, `PriDiff H3 = -32.2 dBc`, `SecDiff H3 = -26.9 dBc`, `BufSE H2/H3 = -11.8 / -33.7 dBc`, `BufDiff H2/H3 = -54.9 / -33.7 dBc`).

### Quantitative Comparison Table (Measured in `ngspice`)

| Fix ID & Topology | $f_0$ (GHz) | $V_{\text{pp,pri}}$ (V) | $P_{\text{DC}}$ (mW) | $P_{\text{out,RF}}$ (dBm) | `PriSE H2` (dBc) | `PriDiff H3` (dBc) | `SecDiff H3` (dBc) | `RFout H2 / H3` (dBc) | `BufDiff H2 / H3` (dBc) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`A0` Baseline (`allem_mid`)** | `10.2798` | `1.170` | `7.65` | `-12.5` | `-44.2` | `-32.2` | `-26.9` | `-11.8 / -33.7` | `-54.9 / -33.7` |
| **`F1g` 1:1 On-Chip Output Balun + `3f0` Shunt Notch + `Ctl=195f` *(Best Overall RF Output)*** | `10.3022` | `1.137` | `7.53` | **`-9.6`** | `-43.0` | **`-45.6`** | **`-40.7`** | **`-62.9 / -40.1`** | **`-61.9 / -37.9`** |
| **`F4` Primary Series-$3f_0$ Shunt Notch (`275f + 102f/261p/3.36Ω`)** | `10.2916` | `1.129` | `7.53` | `-12.7` | `-43.0` | **`-45.8`** | **`-40.6`** | `-12.8 / -24.7` | `—` |
| **`F1f` Shared-$2f_0$ Buffer Tail Trap (`Reb=50Ω, L=500p // 120f`) + Diff LC Buffer Load (`450p + 266f`)** | `10.2762` | `1.168` | `7.85` | `-12.8` | `-43.7` | `-32.1` | `-26.9` | **`-26.3`** `/ -28.0` | **`-63.2`** `/ -27.9` |
| **`F1d` Differential LC Buffer Tank Only (`L=450p, C=266f`, `Reb=82Ω`)** | `10.2799` | `1.170` | `7.64` | `-12.5` | `-43.7` | `-32.2` | `-26.9` | `-13.9 /` **`-48.4`** | **`-63.4 / -47.7`** |
| **`F3` Transformer Pole Rebalance (`Cpri=520f`, Band `001` shift)** | `9.7495` | `1.003` | `7.31` | `-14.2` | `-29.6` | **`-39.3`** | `-29.1` | `-15.8 / -26.5` | `—` |
| **`F7` Class-C Capacitive Base Tap (`Ccc=120f/60f`, `Vbias=1.0V`)** | `10.4439` | `1.089` | **`7.35`** | `-12.9` | **`-44.7`** | **`-35.7`** | **`-31.2`** | `-12.2 / -32.6` | `-53.3 / -32.7` |
| **`F5` Tail Trap Center Retune (`Ctl = 195 fF`)** | `10.2903` | `1.178` | `7.63` | `-12.3` | **`-45.6`** | `-32.1` | `-26.9` | `-11.5 / -36.0` | `—` |
| **`F6` Core Emitter Degeneration (`Re = 5 Ω`)** | `10.2684` | `1.163` | `7.56` | `-12.5` | `-43.4` | `-32.6` | `-27.3` | `-12.0 / -34.4` | `—` |

### Architectural & Engineering Trade-offs

1. **Fix 1 — Output Balun + Differential Readout (`F1g` / Differential Port Extraction)**
   - **Mechanism:** Replaces the two grounded single-ended `50 Ω` pull-ups with a center-tapped 1:1 transformer balun (`350 pH` primary halves, $k_{12} = -0.70$, `750 pH` secondary, $k_{\text{pri-sec}} = \pm 0.75$) feeding a single `50 Ω` load, eliminating the DC `I·50 Ω` headroom loss and magnetically rejecting even harmonics (`v_out+ - v_out-`).
   - **Gain:** Single-ended RF `H2` drops by **`51.1 dB` (`-11.8 → -62.9 dBc`)**; `Pout` rises **`+2.9 dB` (`-12.5 → -9.6 dBm`)** at slightly lower `Pdc` (`7.53 mW`).
   - **Cost:** Requires an extra passive balun structure ($\sim 150\text{–}200\text{ }\mu\text{m}$ diameter, increasing total die area). Also notes that balun magnetic mismatch sets a practical on-chip CMRR limit (~`30–40 dB`), rather than the ideal `-62.9 dBc`.

2. **Fix 2 — Buffer Tail $2f_0$ Trap + Tuned Collector LC Tank (`F1d`, `F1f`)**
   - **Mechanism:** Adds a shared tail network with a $2f_0$ parallel LC choke (`500 pH || 120 fF`) in series with `16 Ω` (preserving total DC `82 Ω` degeneration cleanly without stacking a current-source HBT that would starve the `1.2 V` headroom, as observed in our stacked-tail experiment `F1_diff_tail_buf` where `Pdc` collapsed to `5.48 mW`), plus a collector resonant LC filter at `f0` (`450 pH` chokes + `266 fF` diff cap).
   - **Gain:** `F1d` alone suppresses differential buffer `H3` by **`14.0 dB` (`-33.7 → -47.7 dBc`)** and `H2` to `-63.4 dBc` with zero DC power penalty (`7.64 mW`). `F1f` additionally cuts single-ended `BufSE H2` by **`14.5 dB` (`-11.8 → -26.3 dBc`)**. (Note: decreasing `Reb1/Reb2` too aggressively from `82 → 20 Ω` in `F1e` boosted `Pout` to `-11.3 dBm` and cut `BufSE H2` to `-23.8 dBc`, but overdrove differential limiting and raised `BufDiff H3` to `-12.1 dBc`).
   - **Cost:** Adds 1–2 small spirals on the buffer side (`TopMetal2`) and limits buffer bandwidth compared to resistive pull-ups.

3. **Fix 3 — Primary $3f_0$ Series-LC Shunt Trap (`F4`) vs. Intentional Class-F3 Wave-Shaping**
   - **Mechanism:** Splits `Cpri` (`390 fF`) into `275 fF` plus a series `Ctrap3f = 102 fF`, `Ltrap3f = 261 pH` ($Q = 15$, $R = 3.36\text{ }\Omega$) resonating at $3f_0 = 30.84\text{ GHz}$. Below resonance ($\omega \ll 3\omega_0$), the branch presents $C_{\text{eff}} = C_3 / (1 - 1/9) = 114.8\text{ fF}$, preserving $C_{\text{pri,tot}} = 389.8\text{ fF}$ at $f_0$, while presenting a `3.36 Ω` shunt low-impedance short at $3f_0$.
   - **Gain:** Suppresses `PriDiff H3` by **`13.6 dB` (`-32.2 → -45.8 dBc`)** and `SecDiff H3` by **`13.7 dB` (`-26.9 → -40.6 dBc`)** with no `Pdc` increase (`7.53 mW`).
   - **Trade-off (Critical for VCOs):** Unlike a PA/transmitter where $3f_0$ violates spectral masks, a Class-F23 VCO **intentionally** relies on $3\omega_0$ voltage in phase with $\omega_0$ to flatten peak crossings and reduce phase-noise ISF $\Gamma(\phi)$. Shorting $3f_0$ turns the oscillator back into a sinusoidal Class-F2 topology—cleaner output spectrum at the expense of losing Class-F3 $1/f^3$ / thermal noise shaping.

4. **Fix 4 — Transformer Pole-Ratio Rebalancing (`F3`)**
   - **Mechanism:** Moving capacitance from secondary to primary ($C_1 > C_2$, reducing $X = L_2 C_2 / (L_1 C_1)$) pushes $\omega_2/\omega_1 > 3.25$ well above $3f_0$, lowering $|Z_{\text{diff}}(3f_0)|$ (verified at `Cpri = 520 fF`, Band `001`: `PriDiff H3` improves **`7.1 dB`** to `-39.3 dBc`, and similarly in `Band 000` where `PriDiff H3 = -40.0 dBc`).
   - **Cost:** Lowering secondary varactor/bank weight $C_2$ directly shrinks tuning range unless $C_{\text{bank}}$ scales up, and high frequency step-up near $1 - \omega^2(1-k^2)L_2 C_2 \to 0$ still leaves `SecDiff H3` (`-29.1 dBc`) higher than primary.

5. **Fix 5 — Class-C Capacitive Collector-to-Base Tap (`F7`)**
   - **Mechanism:** Replaces direct collector-to-base cross-coupling with a `120 fF / 60 fF` (`0.67×`) capacitive divider biased at `Vbias = 1.00 V`, preventing deep forward conduction of $V_{BC}$ during voltage peaks (`Ic,min` improves **`62%` from `-1.34 mA` to `-0.51 mA`**).
   - **Gain:** Intrinsic transistor current harmonic `Ic H3` drops by **`4.1 dB` (`-8.9 → -13.0 dBc`)**, translating cleanly into `-3.5 dB` lower `PriDiff H3` (`-35.7 dBc`) and `-4.3 dB` lower `SecDiff H3` (`-31.2 dBc`), while reducing `Pdc` (`7.65 → 7.35 mW`).
   - **Cost:** Reduces negative-$g_m$ startup gain at slow/cold/low-$V_{\text{DD}}$ corners unless paired with dynamic startup bias, and adds bias-routing overhead.

6. **Fix 6 — Broadband Tail-Trap Tuning (`F5`) & Why Core Degeneration (`F6`) Is Poor**
   - **Tail tuning (`F5`):** Shifting `Ctl` from `185 fF` to `195 fF` aligns $f_{\text{trap}} = 20.63\text{ GHz}$ directly to $2f_0$ at Band `100` (`PriSE H2` improves to `-45.6 dBc`), but moving $+30\text{ fF}$ further (`225 fF`) drops `PriSE H2` to `-32.6 dBc`. A **2-bit switched `Ctl` capacitor bank** tracking the main band switches keeps $|Z_{\text{tail}}(2f_0)| > 350\text{ }\Omega$ across all `9.66–11.07 GHz` at minimal area penalty (just MIM caps + tiny NMOS switches on the common-mode tail).
   - **Core degeneration (`F6`, `Re = 5 Ω`):** Softens `PriDiff H3` by only **`0.4 dB` (`-32.2 → -32.6 dBc`)** because tank swing (`1.16 Vpp`) dwarfs `I·Re ≈ 10 mV`, while adding `4k_B T R_e` noise directly in series with the switching pair; therefore **not recommended**.
   - **Broadband EM macro-modeling (prerequisite):** Fixing the ground asymmetry in `em/xfmr6.py` and the PEC ground sheet in `em/tail_spiral_em.py`, then synthesizing a broadband state-space/Foster RLC equivalent valid up to `35 GHz`, is required before finalizing exact harmonic numbers across `2f_0` and `3f_0`.

---

## 4. Selected Zero-Area Implementation & Verified Final Results

To suppress 2nd and 3rd harmonics **without adding any inductors, baluns, or passive coil area** (`0` added EM structures; `xfmr_x185` and `tail_spiral` remain completely unchanged), the circuit decks (`netlists/allem_*.cir`) were finalized with the combined zero-area Class-C + tail-retune + degenerated NMOS differential buffer architecture:

1. **Class-C Capacitive Collector-to-Base Tap (Zero Coil Area):**
   - Replaced direct collector-to-base cross-coupling with a `100 fF / 55 fF` capacitive divider (`Ccp_cc`, `Ccn_cc`, `Ccg_p`, `Ccg_n`) and `Rb_cc1 = Rb_cc2 = 6 kΩ` self-bias to `VDD`, eliminating deep forward B-C conduction during tank peaks and cutting reverse collector current `Ic,min` at mid-band by **71.0%** (`-1.34 mA → -0.388 mA`) and intrinsic `I(Vc1) H3` by **5.7 dB** (`-8.9 → -14.62 dBc`).
   - Re-centered `Cpri` (`390 → 410 fF`) to preserve nominal mid-band oscillation (`10.2860 GHz` at Band `100`) while keeping the original 3-bit switch bank (`76/152/304 fF`) and varactor (`Nx=6`) intact.
2. **Tail Trap Re-Centering for the Class-C Core (`Ctl = 185 → 165 fF`):**
   - Moving from direct cross-coupling to the capacitive base divider lowered common-mode tank loading at the emitter node; re-tuning `ctail` to `165 fF` re-aligned the $2f_0$ tail peak directly onto Band `100`, dropping mid-band `PriSE H2` from `-44.2` to **`-57.20 dBc`** (`-13.0 dB`) and `SecSE H2` from `-37.3` to **`-68.91 dBc`** (`-31.6 dB`).
3. **Source-Degenerated NMOS Differential Output Buffer (`Reb = 18 Ω`, Resistive-Degenerated Tail `XM_bt` + `Re_bt = 50 Ω`, `Ccb = 42 fF`):**
   - Replaced the uncoupled Class-AB HBT buffer (`XQb1/2`, `Reb = 82 Ω`, `25.88%` SE THD) with an `sg13_lv_nmos` differential pair (`w=22u, l=0.13u, ng=6`, `Reb1/2 = 18 Ω`) biased at `vb_buf ≈ 1.05 V` (`8k/56k` divider + `300 fF` bypass) over a long-channel current tail (`XM_bt w=20u, l=0.25u, ng=5`, `Re_bt = 50 Ω`, `vg_bt = 0.90 V`), and reduced `Ccb` (`80 → 42 fF`) to keep input swing in the linear small-signal regime.
   - **Zero-inductor area budget:** Zero inductors, transformers, or baluns are added (`em/xfmr_x185` and `em/tail_spiral` remain completely untouched). Replacing `XQb1/2 + Rbb_p/n + Reb1/2` (`2` HBTs + `4` resistors) with `XM_b1/2 + XM_bt` (`3` LV NMOS: `2 × 22u/0.13u`, `1 × 20u/0.25u`) and bias/degeneration resistors keeps active overhead tiny, while net added MIM capacitance (`+200 fF` Class-C coupling `+ 110 fF` shunt `+ 20 fF` `Cpri` trim `+ 600 fF` buffer bias bypass `- 76 fF` `Ccb` reduction `- 20 fF` `Ctl` trim `= +834 fF` net) avoids the large spiral area (`~150–200 µm` diameter) required by an added output balun (`F1g`) or LC buffer chokes (`F1d`/`F1f`). Removed the artificial `.ic v(br/bt/tail/tsrc)` DC clamps so `.ic` seeds only the differential tank (`±10 mV`).

### Final Before vs. After Harmonic & Corner Summary (Verified in `ngspice`)

| Corner (`Rload`) | Baseline → Final $f_0$ (GHz) | Baseline → Final $P_{\text{DC}}$ (mW) | $V_{\text{pp,buf}}$ (V) | `PriSE H2/H3` (dBc) | `SecSE H2/H3` (dBc) | `SecDf H3` (dBc) | `BufSE H2/H3` (dBc) | `BufSE THD` (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`allem_mid` (`50 Ω`)** | `10.2798 → 10.2860` | `7.65 → 7.40` | `0.288 → 0.163` | `-44.2/-32.2 →` **`-57.20/-37.70`** | `-37.3/-26.8 →` **`-68.91/-32.62`** | `-26.9 →` **`-32.66`** | `-11.8/-33.7 →` **`-22.88/-40.41`** | `25.88 →` **`7.27`** |
| **`allem_top` (`50 Ω`)** | `11.0685 → 11.0560` | `7.72 → 7.41` | `0.310 → 0.172` | `-32.1/-39.8 →` **`-39.04/-45.15`** | `-28.7/-28.9 →` **`-36.87/-33.46`** | `-29.0 →` **`-33.53`** | `-10.5/-31.3 →` **`-21.83/-31.65`** | `30.22 →` **`8.54`** |
| **`allem_bot` (`50 Ω`)** | `9.6629 → 9.6884` | `7.44 → 7.39` | `0.260 → 0.146` | `-31.6/-28.8 →` **`-47.72/-35.81`** | `-27.6/-27.3 →` **`-42.37/-34.29`** | `-27.3 →` **`-34.30`** | `-13.6/-29.9 →` **`-24.91/-45.97`** | `21.24 →` **`5.72`** |
| **`allem_load25` (`25 Ω`)** | `10.2816 → 10.2876` | `7.65 → 7.40` | `0.145 → 0.083` | `-44.7/-32.2 →` **`-55.76/-37.70`** | `-37.7/-26.8 →` **`-96.28/-32.63`** | `-26.9 →` **`-32.67`** | `-11.7/-34.0 →` **`-22.43/-38.14`** | `— →` **`7.68`** |
| **`allem_load100` (`100 Ω`)** | `10.2761 → 10.2829` | `7.63 → 7.39` | `0.564 → 0.313` | `-43.1/-32.2 →` **`-59.23/-37.70`** | `-36.5/-26.8 →` **`-60.07/-32.63`** | `-26.8 →` **`-32.67`** | `-12.1/-33.1 →` **`-23.86/-46.81`** | `— →` **`6.45`** |

Additional verification on the finalized topology (`ngspice`, `set num_threads=1`):
- **8-Band Tuning Continuity (24 points, `000`–`111`, `vtune = 0.0/0.6/1.2 V`):** Sweeps monotonically from **`9.6884 GHz`** (`111`) to **`11.0560 GHz`** (`000`) (`1.3676 GHz`, `13.19%`), with **`+51.4 MHz` to `+63.2 MHz` overlap** across every adjacent sub-band and zero blind spots.
- **Unseeded Startup & PVT Corners (`no .ic`, `25 µA / 100 ps` differential `Ikick`):** Verified cold startup and steady-state harmonics match `.ic` runs identically at `TT 1.2 V 27°C` (`top`, `mid`, `bot`), **`SS 1.08 V 27°C`** (`mid`: `10.2667 GHz`, `0.906 Vpp`, `5.44 mW`; `bot`: `9.6824 GHz`, `0.727 Vpp`, `5.43 mW`), and **`FF 1.32 V -40°C`** (`top`: `11.1034 GHz`, `1.467 Vpp`, `10.10 mW`).
- **Remaining physical trade-off without inductors:** Differential output power delivered across `2×50 Ω` pull-ups decreases from `-9.7 dBm` (`0.288 Vpp`) to `-14.69 dBm` (`0.163 Vpp`) at mid-band because the linearized NMOS diff pair uses lower bias current (`Pdc` improves `-3.3%` from `7.65` to `7.40 mW`) and smaller `Ccb` (`42 fF`) to preserve Class-A linearity (`THD 25.88% → 7.27%`). Recovering `+5 dB` higher RF output without degrading `H2` requires either higher buffer tail current or an on-chip output balun (`F1g`), which adds coil area.

---

## 5. Symmetric Broadband EM Upgrade & 8-Finger Electrothermal Verification

Following the Section 2.2 EM audit, both passive extraction defects and the narrowband lumped-fit limitation were resolved directly in `openEMS` and `ngspice` without increasing spiral footprint:

1. **Symmetric 5-Port Transformer (`em/xfmr6_sym.py`, `em/assemble_5port_sym.py` → `em/x185_sym_5port.s5p`):**
   - Enforced exact $x \leftrightarrow -x$ mirror symmetry (`XMIN, XMAX = ±(o+45)`) and a closed halo guard ring, eliminating the `-137.5..-127.5 µm` ground-frame skew (`|S44 - S55| = 0.0000` vs. `0.1897` previously). Extracted at `10.38 GHz`: $L_{\mathrm{pri}} = 338.32\,\mathrm{pH}$, $Q_{\mathrm{pri}} = 18.08$, $L_{\mathrm{sec}} = 338.60\,\mathrm{pH}$, $Q_{\mathrm{sec}} = 14.41$, $|k_{\mathrm{diff}}| = 0.7781$.
2. **Strictly Passive Broadband Vector Fitting (`em/vf_xfmr_sym.py` → `em/xfmr_x185_sym_vf2.sub`):**
   - Projected the $0.023\%$ FDTD numerical overshoot ($\max(\sigma) = 1.000230 \to \le 0.9990$) via SVD prior to Vector Fitting (`n_poles_real=3`, `n_poles_cmplx=6`, `fit_proportional=False`), producing a **passive-by-construction** (`is_passive = True`) 5-port macromodel across `0.5–35.0 GHz`. `ngspice` `.ac` differential tank impedance error vs. `x185_sym_5port.s5p` drops from `30.5%` (earlier passivity-perturbed fit) to **`0.524%` at `10.3 GHz`** ($437.60$ vs. $439.50\,\Omega$), **`0.029%` at `20.6 GHz`** ($6.49\,\Omega$), and **`0.125%` at `30.9 GHz`** ($46.40$ vs. $46.42\,\Omega$).
3. **Unshielded Tail Spiral (`em/tail_spiral_em_sym.py` → `em/tail_spiral_sym.s2p`, `em/tail_spiral_sym.sub`):**
   - Replaced the solid PEC sheet beneath the turns with a $15\,\mu\mathrm{m}$ hollow perimeter ground ring, lifting `20.45 GHz` inductance from `270.6 pH` (`Q = 13.7`) to **`534.4 pH` (`R = 2.32 Ω`, `Q_tail = 29.5`, `C_sub = 14.1 fF`)**.
4. **Updated Full-Symmetry Decks (`Cpri = 485 fF`, `Ctl = 62 fF`, `Ccb = 18 fF`):**
   - Because $Q_{\mathrm{pri}}$ rises from `13.2` to `18.08` and $|Z_{\mathrm{tail}}(2f_0)|$ peaks at `2142 Ω @ 21.44 GHz` (with `28 fF` core common-mode loading), `Vpp,pri` nearly doubles (`1.084 V → 1.975 V` mid-band), `Ccb` was scaled down to `18 fF` to prevent buffer overdrive, and `Cpri` / `Ctl` were re-centered to `485 fF` / `62 fF`.

### Final Symmetric Broadband EM Corner & Harmonic Summary (`ngspice`)

| Deck / Condition | $f_0$ (GHz) | $V_{\text{pp,pri}} / V_{\text{pp,sec}}$ (V) | $P_{\text{DC}}$ (mW) | $P_{\text{out,diff}}$ (dBm) | `PriSE H2/H3` (dBc) | `SecSE H2/H3` (dBc) | `PriDF / SecDF H3` (dBc) | `BufSE H2/H3` (dBc) | `BufSE THD` (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`allem_mid` (`Band 100`, `50 Ω`)** | `10.1952` | `1.975 / 1.830` | `7.45` | `-13.70` | `-43.99 / -41.04` | `-42.23 / -32.69` | `-41.01 / -32.74` | `-21.45 / -31.50` | `8.89` |
| **`allem_top` (`Band 000`, `50 Ω`)** | `10.7680` | `2.135 / 1.835` | `7.45` | `-13.56` | `-43.79 / -47.92` | `-44.54 / -37.24` | `-48.06 / -37.32` | `-21.26 / -28.15` | `9.51` |
| **`allem_bot` (`Band 111`, `50 Ω`)** | `9.7434` | `1.722 / 1.685` | `7.44` | `-14.32` | `-43.30 / -35.83` | `-40.58 / -30.61` | `-35.83 / -30.60` | `-22.58 / -37.87` | `7.56` |
| **`allem_load25` (`Band 100`, `25 Ω`)** | `10.1957` | `1.976 / 1.830` | `7.45` | `-16.47` | `-44.06 / -41.05` | `-42.32 / -32.70` | `-41.02 / -32.75` | `-20.91 / -30.06` | `9.55` |
| **`allem_load100` (`Band 100`, `100 Ω`)** | `10.1942` | `1.974 / 1.829` | `7.44` | `-11.19` | `-43.83 / -41.01` | `-42.03 / -32.68` | `-40.99 / -32.73` | `-22.60 / -34.61` | `7.66` |

- **40-Point 8-Band Tuning Continuity (`000`–`111`, `Vtune ∈ {0.0, 0.3, 0.6, 0.9, 1.2} V`):** Continuous coverage from **`9.7434` to `10.7679 GHz`** (`9.99%` TR) with **`+30.76` to `+38.11 MHz`** overlap across all 7 adjacent sub-band transitions; `PriSE H2` spans `-54.19` to `-40.30 dBc`, `SecDF H3` `-37.51` to `-30.22 dBc`, and `BufSE THD` `7.56%` to `9.82%`.
- **Buffer Isolation, Supply Pushing, & Unseeded Startup:** Differential `S22 = -27.35 dB` (`Z_out,diff = 92.23 - j2.76 Ω` at `10.195 GHz`), 8-phase $360^\circ$ complex **VSWR `2:1` pulling = `1.41 MHz`** (`10.19430–10.19571 GHz`), supply pushing (`1.08–1.32 V`) = **`-3.3 MHz/V`** (`10.1960 → 10.1952 GHz`), and zero-`.ic` `Ikick` cold startup succeeds at `TT 1.20 V 27°C` (`10.1951 GHz`, `1.976 Vpp`), `SS 1.08 V 27°C` (`bot`: `9.7357 GHz`, `1.540 Vpp`, `5.48 mW`), and `FF 1.32 V -40°C` (`top`: `10.8011 GHz`, `2.377 Vpp`, `10.15 mW`).
- **8-Finger Coupled Electrothermal Verification (`npn13G2l_5t`):** Splitting `XQ1/XQ2` into `8 × (Nx=1, selft=1)` with `Balanethiram (2016)` static inter-finger coupling ($c_{ij} \in [0.04, 0.23]$) and `Müller (2022)` $\alpha_{P_D} = 6.3\,\mathrm{W}^{-1}$ raises center-finger temperature rise from `+0.512 K` (uncoupled `8×1`) to **`+1.102 K`** (vs. `+0.915 K` outer fingers `1/8`), shifting frequency by only `-0.07 MHz` (`10.14583 → 10.14576 GHz`; `selft=0` = `10.14607 GHz`, `7.448–7.449 mW`).
