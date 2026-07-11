# 6.4a — RocketCEA feasibility spike (2026-07-12)

**Verdict: FEASIBLE, in-process, in the main venv.** The plan's failure
expectation is obsolete: rocketcea 1.2.3 ships a prebuilt `cp314` Windows
wheel (`rocketcea-1.2.3-cp314-cp314-win_amd64.whl`), so no Fortran toolchain
and **no separate py3.12 venv** are needed (that machine constraint from 3.1
— no py3.12 installed — is moot). Installed and pinned in requirements.txt.

## What was run

`spike_cea.py` (scratchpad; transcribed here) on `test1/venv` python 3.14.6:

1. **Stock-library sanity** — LOX/LH2, Pc = 1000 psia, MR = 6, ε = 40:
   `Isp(vac) = 451.7 s` (textbook ~455 s; equilibrium/ODE flavor dependent).

2. **KNSB 65/35 as custom cards** (`add_new_oxidizer` / `add_new_fuel`):

   ```
   oxid KNO3(S)      K 1 N 1 O 3    h,cal = -118220.  rho = 2.109
   fuel C6H14O6(S)   C 6 H 14 O 6   h,cal = -323540.  rho = 1.489
   ```

   (KNO3 ΔHf = −494.6 kJ/mol, D-sorbitol ΔHf = −1353.7 kJ/mol, standard
   literature values.) MR = 65/35. Results:

   | Pc [MPa] | Tc [°R] | **Tc [K]** | MW [g/mol] | γ (chamber) |
   |---|---|---|---|---|
   | 2.0 | 2835.5 | 1575.3 | 35.29 | 1.1231 |
   | 5.0 | 2870.8 | **1594.9** | 35.38 | 1.1270 |
   | 8.0 | 2882.0 | 1601.1 | 35.42 | 1.1284 |

   c\* @5 MPa = 910.3 m/s.

## Reading the numbers (unit and convention traps for 6.4b)

- **`get_Tcomb` returns Rankine.** 2870.8 °R = 1594.9 K — right on Nakka's
  published ~1600 K flame temperature for KNSB. This is the strongest
  validation the spike produced.
- CEA's chamber **MW = 35.4** vs openMotor's KNSB **M = 39.9**: different
  conventions. CEA's MolWt here counts the mixture one way; openMotor's tab
  M is the effective mixture value that makes the ρRT closure come out
  right. 6.4b must decide ONE convention and derive the others — the clean
  path is CEA's gas-phase properties + condensed mass fraction ψ, feeding
  Step 6.2's two-phase machinery (γ_gas, M_gas, ψ, Cs) instead of baking an
  effective M. That keeps the thermochem table physically labeled.
- c\* 910 vs openMotor's ideal 885 m/s: CEA shifting equilibrium sits a few
  percent above the effective values a KN motor delivers — expected; a/n and
  η_c* remain empirical (6.1 characterization), thermochem only supplies
  (γ, T0, M / ψ).

## Recommendation for 6.4b

Live CEA is available in-process, so 6.4b can offer "Generate tabs from
thermochemistry" directly from rocketcea instead of shipping pregenerated
JSON tables — with the pregenerated-table path kept as the offline fallback
the plan already specifies (PyInstaller onedir must not depend on CEA's
Fortran runtime working on the target machine untested; decide at 8.1).
Open items for 6.4b: extract gas-only γ/M and condensed fraction from the
CEA output (`get_SpeciesMassFractions` / full output parse), Cs of K2CO3,
and the Pc grid the tabs should sample.

No product code was touched; requirements.txt pins rocketcea==1.2.3.
