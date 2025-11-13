### Overview
This document summarizes known modeling/implementation limitations and outlines the code structure and relationships among functions in the SymSim-Origin repository.


### Current limitations and assumptions
- **Radiation force modeling (time domain)**: Implemented as linear velocity-proportional damping using frequency-fixed `C` and mass using frequency-fixed `A` (no memory effects). The Cummins equation (IRF convolution or state-space approximation) is not used, which can bias decay rates and natural frequencies in broadband seas.
  - Code: `src/functions/hydrodynamics/calculate_restoring_and_damping.m`, `src/functions/BEM/process_hydro.m`.

- **Single-frequency hydrodynamic coefficients for multi-frequency cases**: For free decay and irregular seas, hydrodynamic coefficients are interpolated at one “wave frequency” (`T_wave`) and treated as constants across time/frequency. This is not defensible for broadband excitation or decay characterization.
  - Code: `src/functions/BEM/process_hydro.m` interpolates `A(ω), C(ω)` at one `w_wave`.

- **Wave heading selection is hardcoded**: Excitation RAOs use a fixed heading index (β) set to column `2`. Directional changes or sweeps are not parameterized.
  - Code: `src/functions/BEM/process_hydro.m` uses `hydro.ex_re(:,2,:)` and `hydro.ex_im(:,2,:)`.

- **Planar 3-DOF rigid-body platform**: Only surge (x), heave (z), and pitch (θ) are modeled. Sway, roll, yaw are neglected; lateral separation effects of columns are projected into 2D.
  - Affects: dynamic fidelity for non-head seas and coupled modes.

- **No viscous/Morison drag**: Hydrodynamics are purely potential-flow linear; quadratic drag and vortex shedding are neglected. This can underpredict damping in large waves or at high velocities.

- **Hydrostatics assumed constant**: `K` (restoring) is taken as constant (from AQWA hydrostatic matrix) for the modeled draft/CG and 3-DOF subset. Ensure platform+tower+nacelle CG/draft used in dynamics matches the AQWA model setup to avoid restoring inconsistencies.

- **Irregular wave synthesis (Bretschneider) without directional spreading**: Spectrum is 1D; a single heading is used. No wave spreading is applied.
  - Code: `src/functions/hydrodynamics/excitation_force_irregular_3DOF.m`.

- **Regular/irregular excitation sign/phase conventions**: Implementations follow `Re{F_exc e^{iωt}} = Fre cos(ωt) − Fim sin(ωt)`. Comments note this, but sign conventions should be validated against AQWA reference point and body sign conventions for each campaign.
  - Code: `src/functions/hydrodynamics/excitation_force_regular_3DOF.m`, `src/functions/hydrodynamics/excitation_force_irregular_3DOF.m`.

- **TMD rotational inertias (J2–J4) require a clear modeling choice**: If tuned masses are point masses sliding without spinning, set `J2=J3=J4=0`. If they are rigid bodies rotating with the platform, provide `J2–J4` about their own CGs (not parallel-axis shifted). Supplying parallel-axis values while the equations also add `m d^2` will double count.
  - Code: `src/functions/dynamics/ode/calculate_left_hand_matrix_TMD.m`.

- **No turbine aerodynamics or controller coupling**: Rotor/nacelle effects are included as lumped masses/inertias only. No aero loads or control system dynamics are modeled.

- **Mooring/structural flexibility not modeled**: No mooring line dynamics or flexible modes; the platform is rigid.

- **Second-order wave loads not included**: Only linear (first-order) excitation is modeled; no mean drift or quadratic loads.

- **Discretization and interpolation choices**: Excitation and coefficients are interpolated linearly in frequency. Accuracy depends on AQWA frequency resolution and interpolation quality.


### Code structure and relationships
- **BEM data ingestion and processing**
  - `src/functions/BEM/Read_AQWA2.m` (function `Read_AQWA`):
    - Reads AQWA `.AH1` and `.LIS` outputs.
    - Populates hydrodynamic data: added mass `A(i,j,ω)`, radiation damping `B(i,j,ω)`, hydrostatic stiffness `C`, excitation magnitude/phase, real/imag, headings `beta`, frequencies `w`.
  - `src/functions/BEM/process_hydro.m`:
    - Inputs: raw `hydro` from reader and a target `T_wave`.
    - Interpolates `A(ω), C(ω)` and excitation coefficients at `w_wave = 2π/T_wave`.
    - Extracts `K` from hydrostatics (`hydro.C`) and assembles a reduced 3×3 set for surge-heave-pitch (1,3,5 DOFs).
    - Notes: uses a hardcoded wave heading index (`2`) for excitation; consider parameterizing this.
    - Output: `BEM` struct with reduced `A, C, K`, frequency vector `w`, and excitation components (real/imag and full vectors for interpolation).

- **Hydrodynamics (time-domain forces)**
  - `src/functions/hydrodynamics/calculate_restoring_and_damping.m`:
    - Returns hydrostatic restoring `f_b = -K*x` and radiation damping `f_rad = -C*x_dot` using the reduced matrices from `BEM` (no IRF).
  - `src/functions/hydrodynamics/excitation_force_regular_3DOF.m`:
    - Regular wave force using `Re{(H/2) F_exc e^{iωt}}` with `Fre` and `Fim` at the chosen `w_wave` and heading.
  - `src/functions/hydrodynamics/excitation_force_irregular_3DOF.m`:
    - Irregular force synthesis with Bretschneider spectrum, `A_j = sqrt(2 S(ω_j) Δω)`, and per-frequency random phases `φ_j`.
    - Interpolates excitation RAOs across `w_spectrum` using the vectors stored in `BEM`.
  - Other helpers (present in tree): `calculate_irregular_spectra.m`, `generateRegularWaveExcitations.m` (if used in examples).

- **Dynamics assembly (ODE matrices/vectors)**
  - `src/functions/dynamics/ode/calculate_left_hand_matrix_TMD.m`:
    - Symbolically generated mass/added-mass coupling matrix for the 6-state system `[x1, z1, θ1, L2, L3, L4]`. Includes `A11...A55`, `J1...J4`, masses, and geometry (`L_x, L_z`).
    - Returns a 6×6 matrix for full 3-DOF coupled motion (surge-heave-pitch) with TMDs.
    - Includes coupling between platform DOFs via full added mass matrix and geometric terms that account for platform rotation affecting TMD positions.
  - `src/functions/dynamics/ode/calculate_left_hand_matrix_heave_TMD.m`:
    - Simplified 1-DOF (heave-only) version for the 4-state system `[z1, L2, L3, L4]`.
    - Returns a 4×4 matrix with only vertical motion (no surge/pitch coupling).
    - Uses only `A33` (heave added mass); no geometric coupling or rotational inertia terms.
    - Use case: faster frequency-domain analysis or when pitch coupling is negligible.
  - **Comparison**: The full TMD version models coupled 3D motion with platform rotation effects, while the heave-only version is a simplified decoupled model for vertical motion analysis. Use the full version when pitch motion significantly affects TMD dynamics; use the heave-only version for faster computation when coupling can be neglected.
  - `src/functions/dynamics/ode/calculate_right_hand_vector_TMD.m`:
    - Symbolically generated right-hand side including internal TMD spring-damper terms and kinematic couplings (functions of `θ`, `θ̇`, `Lk`, `L̇k`).
  - Non-TMD variants exist (heave-only and no-TMD/TID versions) under the same directory.
  - Frequency-domain helpers exist under `src/functions/dynamics/frequency/` for FD analyses.

- **ODE wrappers for scenarios**
  - `src/functions/odefuns/odefun_*.m`:
    - Scenario-specific ODE functions (no PTO, regular/irregular waves, TMD/TID variants). These call:
      - Hydrodynamic forces (restoring/damping and excitation)
      - Dynamics assembly (left-hand matrix and right-hand vector)
    - Provide the interface for integrators (e.g., `ode45`, etc.).

- **Simulation orchestration**
  - `src/run_dynamic_study.m` and example scripts:
    - Examples in `examples/OC4/*.m` set parameters, read/process AQWA, configure waves (regular/irregular), and run time simulations using the ODE wrappers.

- **Optimization**
  - `src/functions/optimization/objfun_*.m`:
    - Objective functions for FD/TD scenarios (e.g., tuning mass/damping parameters).

- **Energy and diagnostics**
  - `src/functions/dynamics/energy/*`:
    - Kinetic/potential/total energy calculators (TMD/TID variants, heave-only variants).

- **Positions/velocities and system dynamics utility**
  - `src/functions/dynamics/positions/*`:
    - Helpers that compute positions/velocities and potentially aggregate system dynamics terms.

- **Visualization**
  - `src/functions/visualization/*`:
    - Animations, rotation helpers, plotting utilities.


### Suggested improvements (roadmap)
- Add radiation memory effects: IRF-based convolution (Cummins) or a fitted state-space model from `A(ω), B(ω)` to capture frequency dependence and decay correctly.
- Parameterize wave heading β selection (and optionally add directional spreading for irregular seas).
- Add viscous drag (e.g., quadratic Morison) with calibrated coefficients for each DOF.
- Extend to 6-DOF rigid-body dynamics or selectively add sway/roll/yaw if needed.
- Add mooring models (linearized or full quasi-static/dynamic) and second-order wave loads where relevant.
- Clarify and enforce TMD inertia modeling path (point-mass vs rigid body) via parameter validation.


