# Non-Isothermal Packed-Bed Catalytic Reactor (PBR) Simulator — *o*-Xylene to Phthalic Anhydride

A self-contained **MATLAB / GNU Octave** simulation script modeling a 1D pseudo-homogeneous non-isothermal packed-bed catalytic reactor (PBR) for the partial oxidation of *o*-xylene to phthalic anhydride over a *V<sub>2</sub>O<sub>5</sub>/TiO<sub>2</sub>* catalyst, including Ergun-type pressure drop and parametric sensitivity analysis of the bed hot spot with respect to coolant temperature (*T<sub>a</sub>*).

## Process & Modeling Overview
- **Reaction system:** Catalytic partial oxidation of dilute *o*-xylene in excess air over *V<sub>2</sub>O<sub>5</sub>/TiO<sub>2</sub>* (exothermic gas-phase reaction).
- **Coupled ODE system along catalyst mass (*W*):**
  - **Molar balance:** Conversion of *o*-xylene (*X*) driven by an Arrhenius-type apparent rate law accounting for gas expansion/temperature and pressure drop (*P/P<sub>0</sub>*).
  - **Energy balance:** Heat release from exothermic reaction vs. heat removal across a cooling jacket at temperature *T<sub>a</sub>* with overall heat-transfer coefficient *Ua*.
  - **Pressure drop:** Axial pressure ratio decay (*y<sub>P</sub> = P/P<sub>0</sub>*) along the packed bed.
- **Numerical method:** Fixed-step 4th-order Runge–Kutta (`RK4`) integrator with physical state bounds for full portability across MATLAB and GNU Octave without external toolboxes.

## Outputs & Two-Panel Visualization
1. **Left Panel — Axial Reactor Profile (Base Case, *T<sub>a</sub> = 628 K*)**: Tracks *o*-xylene conversion (*X*), relative pressure (*P/P<sub>0</sub>*), and bed temperature (*T*) across *50 kg* of *V<sub>2</sub>O<sub>5</sub>/TiO<sub>2</sub>*, highlighting the hot spot (~923.5 K).
2. **Right Panel — Parametric Sensitivity to Coolant Temperature (*T<sub>a</sub>*):** Evaluates temperature profiles and peak hot-spot temperatures across *T<sub>a</sub>* in *618, 628, 635, 642 K*} to illustrate thermal sensitivity and runaway margin.

## How to Run
1. Clone the repository or download `pbr_phthalic_anhydride_simulator.m`.
2. Run the script directly in **MATLAB** or **GNU Octave**:
   ```matlab
   pbr_phthalic_anhydride_simulator
