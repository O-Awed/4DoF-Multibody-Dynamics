# FFA — 4-DOF Parallel-Linkage Arm on Linear Rail (Simscape Multibody)

A complete SolidWorks-to-Simscape Multibody digital twin, closed-form kinematic & differential solver, switched-payload Euler-Lagrange dynamics validator, and interactive grid-based Pick-and-Place simulation for the **FFA (Final Full Assembly)** 4-DOF parallel-linkage robotic arm mounted on a `1000 mm` 2040 aluminum linear rail.

<p align="center">
  <img src="docs/figs/ffa_mechanics_explorer.gif" alt="FFA 4-DOF Arm Pick-and-Place in Simscape Mechanics Explorer" width="840"/>
</p>

> **Mechanics Explorer Simulation (`Pick [1, 4, 4]` → `Place [-1, 5, 10]`, `100 g` Switched Payload):** The arm starts at CAD Home, translates along the 2040 rail and rotates over the dual `8×12` (`40×40 mm`) ground grids, picks up the 2-part workpiece (`PieceFinal` + `Geneh`) at `t = 5.0 s`, carries it across the rail, drops it onto the target cell under gravity (`9806.65 mm/s²`) at `t = 11.5 s`, and retracts cleanly.

---

## What Was Built

1. **CAD-to-Simscape Multibody Digital Twin (`FA4.SLDASM` → `FA4.xml` → `FFA.slx`)**
   - Imported SolidWorks assembly parts (`.STEP` bodies and exact mass/inertia tensors in `FA4_DataFile.m`) into a clean, modular Simulink/Simscape model built programmatically via `build_FFA.m`.
   - **4 Active DOFs:**
     - `Prismatic`: Linear rail carriage travel along `+Z` (`0` to `890 mm`)
     - `Revolute`: Turret yaw `q0` (`-90°` to `+90°` about `+Y`)
     - `Revolute5`: Main shoulder (`l1 = 148 mm`, `q5 ∈ [-65°, +35°]`)
     - `Revolute7`: Rear crank (`r_c = 54 mm`, `q7 ∈ [-213°, -107°]`) driving the forearm (`l2 = 160 mm`) 1:1 through closed parallelogram Loop 1
   - **3 Closed Four-Bar Parallelogram Loops:** Passively keep the end-effector electromagnet strictly vertical (`dφ_ee/dt = 0`, `0.0000°` tilt error) throughout the entire workspace.
   - **Dual `8×12` Ground Grid & 2-Part 3D Workpiece:** Procedurally generated checkerboard floor tiles (`generate_ground_grid_stl.m`) at `Y = -37.347 mm` flanking both `-X` and `+X` sides of the rail, plus a detached 2-part workpiece driven by `workpiece_3d_pose_FFA.m` and a `Switched_Payload` point-mass block (`electromagnet_payload_FFA.m`).

2. **Closed-Form Kinematics, Spatial Jacobian & Singularity Guards**
   - Analytical forward (`FK.m`) and elbow-up inverse kinematics (`IK.m`) in millimeter/degree units with standalone and coupled (`35° ≤ q5 - q7 ≤ 150°`) collision/singularity limits (`IK_and_Limit_Guard`).
   - Analytical spatial Jacobian `J(q)` (`jacobian_FFA.m`) and Yoshikawa manipulability analysis enforcing `q5 ≤ +35°` to prevent Loop-2 collinearity at `+55°`.

3. **Quintic Trajectory Planning & Grid-Coordinate Pipeline**
   - Converts `[side, row, col]` Pick/Place grid coordinates into optimal `7×4` Cartesian + rail waypoints (`grid_to_waypoints_FFA.m`) and blends them with C² quintic polynomials (`quintic_traj.m`, `plan_trajectory_FFA.m`).
   - Supports **Joint-Space (`Interp_Mode = 0`)** for minimum torque transients and **Task-Space Straight-Line (`Interp_Mode = 1`)** using `J⁻¹` velocity mapping to eliminate lateral plunge bow (`0.000 mm`).

4. **Switched-Payload Euler-Lagrange Dynamics & Actuator Sizing**
   - Symbolic 9-body Lagrangian derivation (`euler_lagrange_FFA.m` → `compute_torques_EL.m`) including the time-varying switched electromagnet payload `m_pay(t)`.
   - Cross-validated against zero-damping Simscape Multibody and used to size MG995 servos across a `0–500 g` continuous payload sweep (`run_all_FFA.m`).

---

## Mechanical & Simulink Architecture

### 3D Kinematic Postures & Closed-Loop Parallelogram Geometry
![Mechanical Architecture](docs/figs/fig_mech_architecture.png)
*Left: 3D trajectory over the 1000 mm 2040 rail and dual `8×12` (`40×40 mm`) ground grids. Right: 2D three-loop closed parallelogram schematic showing the shoulder (`l1 = 148 mm`), forearm (`l2 = 160 mm`), rear crank (`r_c = 54 mm`), and leveling linkage enforcing zero end-effector tilt.*

### Top-Level Simulink Pipeline (`FFA.slx`)
![Simulink Top Level](docs/figs/simulink_top_level.png)
*Left-to-right signal flow: 9 user-editable top-level `Constant` blocks → `Trajectory_Planner` → `IK_and_Limit_Guard` → `FFA_Plant` (Simscape Multibody + `Switched_Payload` + `Workpiece_2Part` + `Ground_Grid_8x12`) → `Logging_and_Scopes`.*

<details>
<summary>Subsystem Diagrams (Trajectory Planner, IK &amp; Limit Guard, Simscape Plant, Logging &amp; Scopes)</summary>

| Subsystem | Diagram |
|---|---|
| **Trajectory Planner** | ![Trajectory Planner](docs/figs/simulink_planner.png) |
| **IK & Limit Guard** | ![IK and Limit Guard](docs/figs/simulink_ik_guard.png) |
| **FFA Plant (Simscape)** | ![FFA Plant](docs/figs/simulink_plant.png) |
| **Logging & Scopes** | ![Logging and Scopes](docs/figs/simulink_logging.png) |

</details>

---

## Validation Plots & Results

*(Figures below correspond to the `run_all_FFA.m` suite run with `Pick_Grid_Coord = [1, 4, 4]`, `Place_Grid_Coord = [-1, 5, 10]`, `Payload_Mass_g = 100 g`, `Interp_Mode = 0`; see [`docs/FFA_Simulation_Documentation.pdf`](docs/FFA_Simulation_Documentation.pdf) for the full mathematical derivation and baseline report.)*

### 1. 2D Collision-Free & Singularity-Free Workspace
![2D Workspace](fig1_workspace_FFA.png)
*Planar `(r_fwd, Y)` cross-section comparing raw CAD hard stops (gray) against the safe collision-free and singularity-free workspace (`34,517 mm²`, blue) with all 7 Pick-and-Place waypoints overlaid.*

### 2. Closed-Loop Kinematics Validation (FK/IK vs. Simscape)
![Kinematics Validation](fig2_kinematics_validation_FFA.png)
*Analytical FK/IK vs. Simscape `Transform Sensor` tracking across the 13.5 s cycle: **Max Euclidean error = `0.1523 mm`**, **RMS = `0.0696 mm`** (well under the `0.50 mm` target), and **Max end-effector tilt = `0.0000°`**.*

### 3. Quintic Trajectory Profiles (4 Active DOFs)
![Trajectory Profiles](fig3_trajectory_profiles_FFA.png)
*Commanded vs. simulated position, velocity, and acceleration across `Prismatic z_rail`, `Turret q0`, `Shoulder q5`, and `Crank q7`, showing C² smooth transitions with zero velocity/acceleration at every waypoint.*

### 4. Switched-Payload Euler-Lagrange vs. Simscape Dynamics
![Dynamics Validation](fig4_dynamics_validation_FFA.png)
*Zero-damping cross-validation (`100 g` payload ON at `5.0 s`, OFF at `11.5 s`) between the symbolic 9-body Euler-Lagrange model (`compute_torques_EL.m`) and Simscape Multibody: **Shoulder (`Rev5`) Peak Err = `2.55%` (RMS `2.00%`)**, **Crank (`Rev7`) Peak Err = `1.81%` (RMS `0.75%`)**.*

### 5. Damped Actuator Efforts & MG995 Servo Sizing
![Actuator Sizing](fig5_actuator_sizing_FFA.png)
*Simulated actuator loads with realistic joint damping (`100 g` switched payload):*
- *Rail (`Prismatic`): Peak `2.41 N`, RMS `0.99 N`*
- *Turret (`Revolute`): Peak `56.8 N·mm`, RMS `21.0 N·mm`*
- *Shoulder (`Revolute5`): Peak `412.1 N·mm`, RMS `153.4 N·mm`*
- *Rear Crank (`Revolute7`): Peak `294.1 N·mm`, RMS `201.5 N·mm`*
*All joints stay within MG995 stall (`921.8 N·mm`) and 40% continuous thermal (`368.7 N·mm`) RMS limits.*

### 6. Differential Kinematics & Loop-2 Singularity Guard
![Manipulability and Singularity](fig6_manipulability_FFA.png)
*Left: Yoshikawa spatial manipulability `w(q) = √det(J·Jᵀ)` across the safe `(r_fwd, Y)` plane. Right: Loop-2 transmission angle `|sin(γ_Loop2)|` and internal pin-force magnification vs. `q5`, showing why clamping `q5 ≤ +35°` avoids the `+55°` collinear singularity.*

### 7. Joint-Space (`Mode 0`) vs. Task-Space Straight-Line (`Mode 1`)
![Task vs Joint Space](fig7_task_vs_joint_space_FFA.png)
*Comparison of Joint-Space (`17.67 mm` lateral bow on the vertical WP2→WP3 plunge) vs. Task-Space Straight-Line (`0.00 mm` plunge bow) over the dual `8×12` ground grid, alongside the resulting joint torque profiles.*

### 8. Full 4-DOF 3D Reachable Workspace
![3D Workspace](fig8_workspace_3d_FFA.png)
*Complete 3D reachable workspace envelope (**Volume = `1.174 × 10⁸ mm³`**) and top-down `(Z, X)` footprint with `Y_max` elevation contours and the dual `8×12` ground grids.*

### 9. 3D Workpiece Pick-Carry-Drop & 0–500 g Payload Sweep
![Payload Sweep](fig9_payload_sweep_FFA.png)
*Left: Vertical elevation tracking of the magnet tip and 2-part workpiece (`Y_piece` resting at `-37.3 mm` ground, lifted at `5.0 s`, dropped at `11.5 s`, and empty arm retracting cleanly). Right: `0–500 g` payload sweep establishing a **`330.7 g` maximum continuous payload capacity** before `Rev7` RMS hits the `368.7 N·mm` MG995 thermal limit.*

---

## How to Run & Customize

**Requirements:** MATLAB R2024b (or compatible), Simulink, Simscape, Simscape Multibody, and Symbolic Math Toolbox (for `euler_lagrange_FFA.m`).

### Option A — Interactive Pick & Place in Simulink + Mechanics Explorer
1. Open `FFA.slx` in MATLAB.
2. Double-click any of the 9 top-level `Constant` blocks on the left to customize:
   - `Use_Grid_Coords`: `1` (automatic `[side, row, col]` grid mode) or `0` (manual `Waypoints_XYZ_mm`)
   - `Pick_Grid_Coord` / `Place_Grid_Coord`: `[side, row, col]` with `side ∈ {-1, +1}`, `row ∈ 1..6`, `col ∈ 1..12`
   - `Interp_Mode`: `0` (Joint-Space quintic) or `1` (Task-Space straight-line quintic)
   - `Payload_Mass_g`: Switched payload mass in grams (`0–330.7 g` continuous)
3. Click **Run** to animate the full 3D Pick-Carry-Drop cycle in Mechanics Explorer.

### Option B — Full Validation & Plot Regeneration
```matlab
run_all_FFA
```
Runs symbolic E-L derivation, FK/IK & Jacobian checks, zero-damping & damped Simscape simulations, Mode 0 vs. Mode 1 comparison, 3D workspace integration, `0–500 g` payload sweep, and regenerates `fig1`–`fig9`.

---

## Repository Structure

| File | Description |
|---|---|
| `FFA.slx` | Main 4-DOF Simulink/Simscape model with top-level `Constant` controls, `Switched_Payload`, `Workpiece_2Part`, and `Ground_Grid_8x12` |
| `FA4_ref.slx` / `FA4.xml` / `*.STEP` | SolidWorks CAD export and reference Simscape Multibody assembly with passive joint state targets |
| `FA4_DataFile.m` / `params_FFA.m` | CAD rigid-body inertias and single-source-of-truth mechanism parameters (`mm`, `deg`, `g`, `N·mm`) |
| `build_FFA.m` | Programmatic builder constructing `FFA.slx` from `FA4_ref.slx` |
| `FK.m` / `IK.m` / `jacobian_FFA.m` | Analytical 4-DOF forward/inverse kinematics and spatial Jacobian / manipulability |
| `grid_to_waypoints_FFA.m` | Maps `[side, row, col]` ground grid coordinates to optimal `7×4` waypoints and rail positions |
| `quintic_traj.m` / `plan_trajectory_FFA.m` | C² quintic trajectory generator (Joint-Space and Task-Space modes) |
| `electromagnet_payload_FFA.m` / `workpiece_3d_pose_FFA.m` | Smooth C² switched payload mass profile and 3D Pick-Carry-Drop workpiece trajectory |
| `euler_lagrange_FFA.m` / `compute_torques_EL.m` | Symbolic 9-body Euler-Lagrange dynamics generator and vectorized torque evaluator |
| `generate_ground_grid_stl.m` / `Ground_*.stl` | Procedural dual `8×12` checkerboard ground grid STL meshes |
| `run_all_FFA.m` | Master validation, dynamics cross-check, payload sweep, and figure generation suite |
| `docs/FFA_Simulation_Documentation.pdf` | Full mathematical reference, print-scale figures, and user guide (`.tex` + `docs/export_doc_figures.m`) |
