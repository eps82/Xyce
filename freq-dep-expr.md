# Frequency-Dependent Expressions in `.AC` and `.HB` Analyses

## 1. Overview

Xyce's expression parser provides the `freq` (or `hertz`) special variable and conditional expressions such as `if(cond, then_val, else_val)`. This modification extends Xyce so that linear passives and linear dependent/independent sources can use frequency-dependent expressions in **both** small-signal **`.AC`** (including `.NOISE` and internal DUT networks in `.LIN`) and large-signal **Harmonic Balance (`.HB`)** simulations.

The primary motivation is RF/microwave circuit analysis—such as **auxiliary generators (AG)** for stability/oscillation analysis and **ADS-style harmonic impedance terminations** (`Z(f0)`, `Z(2*f0)`, etc.)—while preserving zero overhead for standard circuits and enforcing strict semantic guards against ill-posed time-domain or nonlinear combinations.

### Supported Devices

| Netlist Device | Internal Model | Supported Frequency-Dependent Parameters |
| :--- | :--- | :--- |
| `R` | `Resistor` (level 1) | Linear instance (`R`, `M`, `L`, `W`, `TEMP`, etc.) and `.MODEL` (`RSH`, `R`, `TC1`, `TC2`, `TCE`, etc.) |
| `C` | `Capacitor` (level 1) | Linear instance (`C`, `M`, `L`, `W`, `TEMP`, etc.) and `.MODEL` (`C`, `CJ`, `CJSW`, `TC1`, `TC2`, etc.) |
| `L` | `Inductor` (level 1) | Linear instance (`L`, `M`, `TEMP`, etc.) and `.MODEL` (`L`, `TC1`, `TC2`, etc.) |
| `E` | `Vcvs` (level 1) | Standard SPICE linear voltage gain `G` (`E<name> n+ n- nc+ nc- {expr}`) |
| `G` | `VCCS` (level 1) | Standard SPICE linear transconductance `T`, `M` (`G<name> n+ n- nc+ nc- {expr}`) |
| `F` | `Bsrc` (level 1, tagged) | Standard SPICE linear current gain (`F<name> n+ n- Vctrl {expr}`), `M` |
| `H` | `Bsrc` (level 1, tagged) | Standard SPICE linear transresistance (`H<name> n+ n- Vctrl {expr}`) |
| `V`, `P` | `Vsrc` (level 1) | `.AC`: `ACMAG`, `ACPHASE`, `Z0` (non-`.LIN`); `.HB`: `DC`/`SIN`/`PULSE` parameters (`DCV0`, `V0`, `VA`, `FREQ`, `PHASE`, etc.) and port `Z0` |
| `I` | `ISRC` (level 1) | `.AC`: `ACMAG`, `ACPHASE`; `.HB`: `DC`/`SIN`/`PULSE` parameters (`DCV0`, `V0`, `VA`, `FREQ`, `PHASE`, etc.) |

> **Tip:** Because `freq` is evaluated in floating-point arithmetic, use tolerance or range predicates such as `if(abs(freq - f0) < 1e3, ...)` and `if(freq < 1.0, ...)` (for DC) rather than exact equality `freq == f0`. Ensure expressions evaluate cleanly at `freq = 0` Hz for the DC operating point (DCOP).

### Netlist Examples

```spice
.PARAM f0 = 1e9
.PARAM pi = 3.14159265358979323846

* Auxiliary generator: ideal voltage source active only at f0, open-circuited elsewhere via series R/Z
* (or zero impedance at f0 and large impedance elsewhere, depending on AG topology)
Vag   n_ag  n_int SIN(0 0.5 {f0})
Rag   n_int n_osc {if(abs(freq - f0) < 1e3, 1e-6, 1e9)}

* Harmonic-tuned PA load: 100 Ohm at DC, 50 + j*25 Ohm at f0, 2 Ohm at 2*f0, 2 kOhm at 3*f0
Vmeas n_pa  n1    DC 0
Rload n1    n2    {if(freq < 1.0, 100.0, if(abs(freq - f0) < 1e3, 50.0, if(abs(freq - 2*f0) < 1e3, 2.0, 2000.0)))}
Lload n2    0     {if(abs(freq - f0) < 1e3, 25.0/(2*pi*f0), 0.0)}

* Frequency-conditional linear dependent sources
Eamp  out1  0     in 0  {if(abs(freq - f0) < 1e3, 4.0, 1.0)}
Famp  0     out2  Vmeas {if(abs(freq - f0) < 1e3, 3.0, 0.5)}

* Multi-harmonic independent HB stimulus parameterized by {freq}
Vstim in    0     SIN({if(freq < 1.0, 1.0, 0.0)} {if(abs(freq - f0) < 1e3, 2.0, if(abs(freq - 2*f0) < 1e3, 0.5, 0.0))} {freq} 0 0 90)
```

---

## 2. Architecture & Implementation Details

### 2.1 Per-Harmonic Parameter Evaluation (`DeviceMgr` & `HBLoader`)
- **`DeviceMgr::updateFDIntermediateVars`** (`src/DeviceModelPKG/Core/N_DEV_DeviceMgr.C`):
  - Sets `solState_.currFreq_ = frequency` so all Xyce expression ASTs reading `mainXyceExpressionGroup::getFreq()` observe the active harmonic frequency.
  - Re-evaluates frequency-dependent global `.PARAM` expressions (`globals_.expressionVec`).
  - Initializes dependent entity vectors on demand (`setupDependentEntities()`) and iterates over `freqDepEntityPtrVec_` (models before instances), invoking `updateFreqDependentParameters()`, `processParams()`, and `processInstanceParams()` whenever an expression value changes.
  - Allows `freqSolVec == nullptr` strictly for restoring `currFreq_` and device parameters after the harmonic loop without triggering device-level intermediate variable updates.
- **`HBLoader::loadDAEVectors`** (`src/LoaderServicesPKG/N_LOA_HBLoader.C`):
  - Saves `currFreq_` prior to the `i = 0 .. M` harmonic preload loop (`if (!freqLoadAnalysisDone_)`) and restores `currFreq_` and device parameters afterward so subsequent `.STEP` DCOP solves see `0` Hz.

### 2.2 Fixing `.AC` Matrix Caching Under `SEPARATELOAD`
- By default (`separateLoad == true`), `CktLoader` preloads `LINEAR` device matrices once before the `.AC` sweep and reloads only `NONLINEAR` instances at each frequency step.
- Previously, `Resistor`, `Capacitor`, `Inductor`, `Vcvs` (`E`), `VCCS` (`G`), and `Vsrc` (`V`/`P` with `Z0`) returned `isLinearDevice() == true` even when instance or `.MODEL` parameters depended on `freq`, leaving their matrices frozen at `0` Hz during `.AC` whenever no global `.PARAM` forced a full reload. Additionally, `Vcvs` and `VCCS` did not call `updateDependentParameters()` in their constructors, leaving expression-defined gains at `0.0` during DCOP.
- All supported devices now detect frequency dependence (`freqVarDep` / `z0FreqDep`), evaluate dependent parameters during construction for DCOP, and return `isLinearDevice() == false` when frequency-dependent so `.AC` reloads them at every frequency step while keeping constant linear elements cached.

### 2.3 Orthogonal `.HB` Load Partitioning & Zero-Overhead Per-Master Caching
In Harmonic Balance, `HBLoader` executes three distinct device load paths:
1. `LINEAR_FREQ` — frequency-invariant linear matrices (`linAppdFdxPtr_`, `linAppdQdxPtr_`).
2. `NONLINEAR_FREQ` — time-domain evaluation at discrete FFT sample points (`currFreq_ == 0`).
3. `loadFreqDAEVectors` / `loadFreqDAEMatrices` — per-harmonic complex frequency-domain stamping (`freqDFDXMatrix_`, `freqBVector_`), consumed by matrix-free `applyLinearMatrices`, `HBBlockJacobiPrecond`, and `HBDirectSolver`.

To avoid both double-stamping and unnecessary iteration over non-frequency-dependent instances:
- **Dedicated `freqDepInstances_` Cache per `Master`:** Each modified device `Master` (`Resistor`, `Capacitor`, `Inductor`, `Vcvs`, `VCCS`, `Bsrc`, `Vsrc`, `ISRC`) lazily partitions frequency-dependent instances into `freqDepInstances_` via `separateFreqInstanceTypes()`. When `freqDepInstances_.empty()`, `loadFreqDAEVectors` and `loadFreqDAEMatrices` return immediately in `O(1)` time with zero per-instance loop overhead.
- **Complex Stamping (`0 .. M` Harmonics):** Instances in `freqDepInstances_` are excluded from `LINEAR_FREQ` (`isLinearDevice() == false`), skipped in `NONLINEAR_FREQ`, and stamped directly into `fVec`, `bVec`, and `dFdx` at each harmonic:
  - **`Resistor`:** Real conductance $\pm G(f)$.
  - **`Capacitor`:** Complex admittance $\pm j \omega C(f) M$ (plus the `1.0` branch diagonal if `IC=` is active).
  - **`Inductor`:** Full 3-variable MNA equations ($\pm I_{\text{bra}}$ into node KCL and $-(V_+ - V_-) + j \omega L(f) I_{\text{bra}}$ into the branch equation, preserving the DC short-circuit stencil at $\omega = 0$ so `HBDirectSolver` retains all nonzero matrix slots).
  - **`Vcvs` (`E`) & `VCCS` (`G`):** Full VCVS branch equation with $G(f)$ and VCCS transconductance $\pm T(f) M$.
  - **`Bsrc` (strictly linear SPICE `F` and `H`):** Netlist import (`IO::DeviceBlock::extractBehavioralDeviceData` in `src/IOInterfacePKG/N_IO_DeviceBlock.C`) tags `InstanceBlock::linearCCSourceFlag = true` exclusively when translating standard SPICE linear `F` (CCCS) and `H` (CCVS) cards into `Bsrc` devices (`I={(gain)*I(Vctrl)}` or `V={(rm)*I(Vctrl)}`). Only `Bsrc` instances with `linearCCSourceFlag == true` and non-solution-dependent gain are eligible for `freqVarDep` complex stamping in `.HB`.
  - **`Vsrc` (`V`/`P`) & `ISRC` (`I`):** Ignores small-signal-only `ACMAG`/`ACPHASE` when computing HB `freqVarDep`. When non-AC source parameters (`DC`/`SIN`/`PULSE` or `Z0`) depend on `freq`, skips default time-domain/static HB source loading and re-evaluates `calculateFDVars()` + `loadFreqBVector(frequency, bVec)` (plus `Vsrc` branch/port `Z0(f)` MNA terms) at each harmonic. Also fixes `_SIN_DATA::loadFreqBVector` (`else if` on tone matching) so using `{freq}` as the `SIN` frequency parameter does not clobber the DC offset `v0` at `0` Hz.

---

## 3. Design Choices, Trade-Offs, and Safety Guards

Because arbitrary `freq` expressions interact subtly with time-domain analyses, nonlinear FFT evaluation, and post-processing, Xyce enforces the following explicit policies:

### 3.1 Performance & Scaling
- **Zero Overhead When Unused:** Caching `freqDepInstances_` on each device `Master` avoids scanning thousands of ordinary `R`/`L`/`C`/`Bsrc` instances during HB setup when few or no frequency-dependent expressions exist.
- **Pre-existing `HBLoader` Matrix Consolidation:** `HBLoader` consolidates per-harmonic `freqDFDXMatrix_` entries once during preload (`!freqLoadAnalysisDone_`). Since frequency-dependent expressions are intended for a small number of circuit elements (auxiliary generators, port/load terminations), this one-time setup cost is negligible and requires no invasive changes to `HBLoader`'s sparse matrix assembly.

### 3.2 Time-Domain `.TRAN` Warning
- Frequency-conditional impedances or sources (`if(freq == f0, ...)`) generally represent non-causal or steady-state frequency-domain constructs with no direct time-domain differential-equation equivalent; in `.TRAN`, `currFreq_` remains `0` Hz throughout the simulation.
- **Policy:** If a standalone `.TRAN` analysis runs on a netlist containing non-AC frequency-dependent expressions (`DeviceMgr::hasFreqDependentExpressions(false)`), Xyce emits a `UserWarning0` during transient initialization (`DeviceMgr::notify`) alerting the designer that `freq` evaluates to `0` Hz in time-domain simulation. Small-signal `ACMAG`/`ACPHASE` expressions on `V`/`I` sources are excluded from this check so dual `.AC`/`.TRAN` netlists do not produce false alarms.

### 3.3 Transient-Assisted HB (`TAHB`) Auto-Disable & Warning
- By default in Xyce, `.OPTIONS HBINT TAHB=1` is enabled: Xyce runs several cycles of `.TRAN` (at `freq = 0` Hz) to generate an initial guess for the HB Newton solver. When auxiliary generators or harmonic terminations are present, a time-domain startup run evaluates the wrong circuit (for instance, shorting or opening an auxiliary generator across all frequencies) and is counterproductive.
- **Policy (`HB::setHBIntParams` & `HB::doInit`):**
  1. **Implicit default (`TAHB` not specified by user):** When `deviceManager_.hasFreqDependentExpressions(false)` is true and `TAHB` was not explicitly set on `.OPTIONS HBINT`, Xyce **automatically switches** from `taHB_ = 1` to `taHB_ = 2` (DCOP-only initial guess, while keeping `HB::getDCOPFlag() == false` during the HB solve so component `IC=` attributes remain functional) and emits a `UserWarning0` explaining that `TAHB` was auto-disabled.
  2. **Explicit `TAHB=1`:** If the user explicitly wrote `.OPTIONS HBINT TAHB=1`, Xyce respects the setting (`taHB_ = 1`) and emits a `UserWarning0` noting that the transient startup phase evaluates `freq = 0` Hz.

### 3.4 Strict Rejection of Nonlinear & Behavioral `freq` Expressions in `.HB`
- In Harmonic Balance, nonlinear devices are evaluated in the **time domain** at discrete waveform points $x(t_n)$ where all harmonics are superimposed simultaneously; `freq` is undefined in time domain. Silently freezing `freq = 0` or implicitly linearizing a nonlinear `B`-source would produce misleading physics.
- **Policy (`DeviceMgr::validateHBExpressions`):** During `HB::doInit()`, Xyce inspects all frequency-dependent models and instances (ignoring `ACMAG`/`ACPHASE`) and issues a fatal `UserError0` if any unsupported or nonlinear entity depends on `freq`:
  - General behavioral `B`-sources, behavioral `E`/`G` sources (`VALUE={...}`, `TABLE`, `POLY`), and any `F`/`H` card whose gain expression depends on solution variables (`V(...)`, `I(...)`) or `time`.
  - Solution-dependent or time-dependent `R`, `C`, or `L` devices.
  - Nonlinear semiconductor devices and `.MODEL`s (e.g., Diode `D`, BJT `Q`, MOSFET `M`, ADMS models).
  - `V`/`I` transient waveform types without direct frequency-domain HB loading (`PWL`, `EXP`, `SFFM`) that reference `freq`.

### 3.5 Lead / Branch Current Output (`I(...)`, `P(...)`) in `.HB`
- Xyce computes device currents on `.PRINT HB_FD` / `.PRINT HB_TD` through two different mechanisms:
  1. **MNA Branch-Equation Devices (`V`, `P`, `L`, `E`, `H`):** Current is an explicit unknown (`*_BRANCH`) solved directly in the frequency-domain HB solution vector $X(k f_0)$. `I(Vmeas)`, `I(L1)`, `I(E1)`, and `I(H1)` are **exact** for frequency-dependent instances and emit **no warning**.
  2. **Branchless Devices (`R`, `C`, `G`, `F`, `I`):** Xyce normally reconstructs lead currents by evaluating device equations in the time domain (`loadLeadCurrent`) and taking an FFT. Because frequency-dependent instances skip time-domain loading in `.HB` (and `HBLoader` has no per-harmonic frequency-domain lead-current vector assembly), `I(R)` / `P(R)` on those specific instances will read zero.
- **Policy:** When `loadLeadCurrent` is requested in `.HB` on a frequency-dependent `Resistor`, `Capacitor`, `VCCS` (`G`), `Bsrc` CCCS (`F`), or `ISRC` (`I`), Xyce emits a `UserWarning` naming the device and advising the user to insert a `0 V` voltage source in series and print its branch current—matching standard auxiliary-generator practice without invasive changes to `HBLoader`'s output pipeline.

### 3.6 DC Operating Point (`freq = 0` Hz)
- During DCOP (both standalone and the `k = 0` DC harmonic / initial guess of `.HB`), `currFreq_` is `0` Hz. Expressions containing `1/freq` or `1/sqrt(freq)` without a DC guard (`if(freq < 1.0, ...)`) will trigger Xyce's standard expression division-by-zero / evaluation error, prompting the user to define well-posed DC behavior.

### 3.7 Autonomous / Oscillator HB (`HBOSC=1`)
- In autonomous HB (`HBOSC=1`), the fundamental frequency $f_0$ is an additional solver unknown updated at every Newton iteration, and Xyce computes $\partial R_{\text{HB}} / \partial f_0$ via finite differences assuming fixed linear matrices $G$ and $C$ ($\partial(j \omega_k C)/\partial \omega_0 = j k C$), omitting $j \omega_k (\partial C / \partial \omega_0)$ and $\partial G / \partial \omega_0$. Moreover, auxiliary-generator oscillator workflows solve **driven** HB (`HBOSC=0`) with the AG fixing the oscillation frequency and phase.
- **Policy:** Combining `HBOSC=1` with frequency-dependent expressions triggers a fatal `UserError0` in `HB::doInit()`, keeping `HBLoader` one-shot (`!freqLoadAnalysisDone_`) and mathematically consistent.

### 3.8 Interaction with `.AC .SENS` and `.LIN`
- **`.AC .SENS` (`AC::doInit`):** Xyce's AC sensitivity solver computes parameter derivatives $\partial G / \partial p$ and $\partial C / \partial p$; combining `.SENS` with frequency-dependent expressions triggers a fatal `UserError0` rather than risking unverified derivative behavior across frequency-conditional branches.
- **`.LIN` 2-Port / Multi-Port S-Parameter Extraction (`AC::doInit`):** Xyce's `.LIN` post-processor reads each `PORT` (`P`) device's reference impedance `Z0` assuming a static reference impedance across the sweep. Specifying a frequency-dependent `Z0` on a `PORT` device with `.LIN` triggers a fatal `UserError0` (`DeviceMgr::hasFreqDependentPortZ0()`), whereas frequency-dependent linear components **inside the DUT network** remain fully supported in `.LIN`.

---

## 4. Modified Files

- **Analysis & Loader Packages:**
  - `src/AnalysisPKG/N_ANP_AC.C` — `.AC .SENS` and `.LIN` port-`Z0(freq)` guards.
  - `src/AnalysisPKG/N_ANP_HB.h`, `src/AnalysisPKG/N_ANP_HB.C` — `validateHBExpressions()` call, `HBOSC=1` guard, `taHBGiven_` tracking, `TAHB` auto-disable (`taHB_ = 2`) and warnings.
  - `src/LoaderServicesPKG/N_LOA_HBLoader.C` — Save/restore `currFreq_` around the per-harmonic frequency-domain load loop.
- **Device Core & Netlist Import:**
  - `src/DeviceModelPKG/Core/N_DEV_DeviceEntity.h` — `virtual bool isFreqDependentSupportedInHB() const`.
  - `src/DeviceModelPKG/Core/N_DEV_DeviceBlock.h`, `src/DeviceModelPKG/Core/N_DEV_DeviceBlock.C` — `InstanceBlock::linearCCSourceFlag` (including MPI pack/unpack).
  - `src/IOInterfacePKG/N_IO_DeviceBlock.C` — Tag `linearCCSourceFlag = true` strictly for SPICE linear `F` and `H` cards.
  - `src/DeviceModelPKG/Core/N_DEV_DeviceMgr.h`, `src/DeviceModelPKG/Core/N_DEV_DeviceMgr.C` — Per-harmonic parameter updates in `updateFDIntermediateVars`, `.TRAN` warning in `notify(AnalysisEvent)`, `hasFreqDependentExpressions()`, `validateHBExpressions()`, and `hasFreqDependentPortZ0()`.
- **Linear & Source Device Models (`freqDepInstances_` caching, `.AC` `isLinearDevice()`, `.HB` complex stamping, and branchless lead-current warnings):**
  - `src/DeviceModelPKG/OpenModels/N_DEV_Resistor.h`, `src/DeviceModelPKG/OpenModels/N_DEV_Resistor.C`
  - `src/DeviceModelPKG/OpenModels/N_DEV_Capacitor.h`, `src/DeviceModelPKG/OpenModels/N_DEV_Capacitor.C`
  - `src/DeviceModelPKG/OpenModels/N_DEV_Inductor.h`, `src/DeviceModelPKG/OpenModels/N_DEV_Inductor.C`
  - `src/DeviceModelPKG/OpenModels/N_DEV_Vcvs.h`, `src/DeviceModelPKG/OpenModels/N_DEV_Vcvs.C`
  - `src/DeviceModelPKG/OpenModels/N_DEV_VCCS.h`, `src/DeviceModelPKG/OpenModels/N_DEV_VCCS.C`
  - `src/DeviceModelPKG/OpenModels/N_DEV_Bsrc.h`, `src/DeviceModelPKG/OpenModels/N_DEV_Bsrc.C`
  - `src/DeviceModelPKG/OpenModels/N_DEV_Vsrc.h`, `src/DeviceModelPKG/OpenModels/N_DEV_Vsrc.C`
  - `src/DeviceModelPKG/OpenModels/N_DEV_ISRC.h`, `src/DeviceModelPKG/OpenModels/N_DEV_ISRC.C`

---

## 5. Verification Suite

All verification netlists and the automated test runner reside in `MY_BUILD/freq_expr_testbench/`:

1. **`tb_ac_freq_expr.cir` — Small-Signal `.AC` Verification**
   - Sweeps `1 MHz`, `2 MHz`, and `3 MHz` under default `SEPARATELOAD=1`.
   - Verifies frequency-conditional expressions on `R` (with and without global `.PARAM`s), `C`, `L`, `E` (VCVS), `G` (VCCS), `F` (CCCS), `H` (CCVS), `V` (`ACMAG`/`ACPHASE`), `P` (`PORT` `Z0`), and `I` (`ACMAG`/`ACPHASE`).
2. **`tb_hb_linear_all.cir` — Multi-Harmonic `.HB` Linear, Source & `TAHB` Auto-Disable Verification**
   - Runs `.HB 1e6` (`NUMFREQ=5`, DC through `5 MHz`) and verifies complex harmonic voltages across `R`, `C`, `L`, `E`, `G`, `F`, `H`, `V`, `P` (`Z0`), and `I`, while confirming `TAHB` is automatically switched to DCOP startup with a warning.
3. **`tb_hb_nonlinear_pa_load.cir` — Nonlinear Diode Stage with Harmonic-Tuned Termination**
   - Drives a nonlinear SPICE diode (`D1`) into a series `R(freq) + L(freq)` termination and verifies $V_{\text{load}}(k f_0) / I_{\text{load}}(k f_0) = Z_{\text{load}}(k f_0)$ across all 8 harmonics ($k = 0..7$) using MNA branch current `IR(Vmeas)`/`II(Vmeas)` (confirming no false lead-current warning on `Vsrc`).
4. **`tb_hb_edge_cases.cir` — `.STEP`, `.MODEL` Expressions, `LOADTIMESOURCES=0`, and `HBDIRECT`**
   - Exercises `.STEP` over `.HB` with a semiconductor resistor `.MODEL` whose `RSH` depends on `freq`, using `LOADTIMESOURCES=0` and `TYPE=HBDIRECT`.
5. **Warning & Negative-Guard Suite (in `verify_freq_expr.py`)**
   - Verifies `.TRAN` warning, explicit `TAHB=1` warning, branchless `.HB` lead-current (`IR(R2)`) warning, fatal errors on nonlinear `Bsrc`, `E VALUE=`, solution-dependent `R`, and Diode `.MODEL` referencing `freq` in `.HB`, fatal errors on `HBOSC=1`, `.AC .SENS`, and `.LIN` with frequency-dependent port `Z0`, plus a positive `.LIN` S-parameter check with fixed port `Z0=50` and an internal frequency-dependent load.

### Running the Verification Suite

```bash
python3 MY_BUILD/freq_expr_testbench/verify_freq_expr.py
```
