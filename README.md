# An Improved Semi-Empirical Method for Aerodynamic Estimation of Airships

MATLAB implementation of a generalized, physics-based semi-empirical aerodynamic estimation framework for lighter-than-air (LTA) vehicles with arbitrary empennage configurations.

This repository implements the methodology described in the paper:
> [**An Improved Semi-Empirical Method for Aerodynamic Estimation of Airships**](https://arc.aiaa.org/doi/epdf/10.2514/6.2026-4044)  
> *Vatsal Desai<sup>1</sup> and Rajkumar Pant<sup>2</sup>*  
> Aerospace Engineering, Indian Institute of Technology Bombay (IIT Bombay)

---

## 📖 Overview

Computation and infrastructure costs are a significant bottleneck in preliminary airship design. High-fidelity CFD simulations typically require 48–72 hours on high-performance compute clusters, while wind-tunnel testing can cost tens to hundreds of thousands of dollars.

This framework provides a fast, physics-informed analytical estimator capable of evaluating arbitrary empennage topologies (cruciform, inverted-Y, X-tail, etc.) in **under 30 seconds** per configuration, while maintaining error margins below **14%** in comparison to historical wind-tunnel data (e.g., USS Akron and Zeppelin NT class airships).

---

## 🛠️ Core Methodology

The framework couples classical analytical aerodynamic theories with refined empirical corrections:

1. **Hull Geometry & Reference Quantities**: Computes volume ($V$), wetted area ($S_{wet}$ via trapezoidal integration of stations), and volume-based reference area $S_{ref} = V^{2/3}$ to ensure volumetric similarity scaling.
2. **Potential Flow & Apparent Mass**: Employs Lamb's apparent-mass theory for a prolate spheroid, using eccentricity-derived longitudinal ($k_1$) and transverse ($k_3$) apparent-mass coefficients to resolve inviscid normal forces and pitching moments.
3. **Viscous Corrections & Transition**: Attenuates potential-flow forces at incidence to account for flow separation, and utilizes the Schlichting turbulent skin-friction formulation combined with a Hoerner form factor and transition Reynolds adjustments.
4. **Segment-wise Cross-Flow Integration**: Applies Allen & Perkins' viscous cross-flow theory. Rather than using a lumped global coefficient, the hull is discretized axially into segments. Local projected area and local Reynolds numbers are used to integrate the cylinder drag coefficient $C_{D,cyl}(Re)$ along the body.
5. **Fin Aerodynamics & Nonlinear Saturation**: Integrates lifting-line theory with Polhamus' suction-analogy to capture vortex lift. A hyperbolic tangent model is utilized to simulate smooth force saturation and stall behavior without requiring empirical lookup tables.
6. **Dihedral & Interference Effects**: Adjusts stabilizer lift slopes using a Helmboldt–DeLaurier-type interference model to account for body-fin coupling and tail configuration shielding.
7. **Induced and Parasitic Drag**: Accumulates induced drag based on an effective aspect ratio $AR_{eff}$ (defined by an effective span $b_{eff}$) and explicitly incorporates gondola, strut, and cable parasite drag contributions.

---

## 🗂️ Repository Structure

*   `AirshipAero_v8.m` – The primary MATLAB engine containing the aerodynamic computation loop, geometry integration, configuration handlers, and validation routines.
*   `An Improved Semi-Empirical Method for Aerodynamic Estimation of Airships.pdf` – The research paper detailing the underlying physical models, mathematical derivations, and validation cases.
*   `.gitignore` – Configured to prevent MATLAB autosave (`.asv`), workspaces (`.mat`), and compiler outputs from tracking.
*   `LICENSE` – Open-source MIT License.

---

## 🚀 Getting Started (Usage Guide)

To run the simulation, execute the main entry function in MATLAB:

```matlab
results = AirshipAero_v8(config_type, write_csv, out_prefix, validation_mode);
```

### Input Arguments

| Argument | Type | Default | Options / Description |
| :--- | :--- | :--- | :--- |
| `config_type` | `string` | `'cruciform'` | `'cruciform'` (USS Akron), `'inverted-y'`, or `'x-tail'`. |
| `write_csv` | `boolean` | `false` | Set `true` to export tabular results to a CSV file. |
| `out_prefix` | `string` | `'airship_v8'`| Prefix for generated output files. |
| `validation_mode` | `string` | `'uss_akron'`| `'uss_akron'` (runs validation comparison), `'custom'`, or `'none'`. |

### Outputs

The function returns a MATLAB `struct` containing:
*   `alpha_deg`: Sweep range of angles of attack ($-30^\circ$ to $30^\circ$).
*   `CL` / `CD` / `CM_cb`: Finned configuration lift, drag, and moment coefficients (referred to Center of Buoyancy).
*   `CL_bare` / `CD_bare` / `CM_bare`: Bare hull lift, drag, and moment coefficients.
*   `validation`: Calculated RMSE (Root Mean Squared Error) and MAE (Mean Absolute Error) against experimental wind-tunnel benchmarks.
*   `hull`: Calculated geometric parameters ($L$, $d$, $V$, $S_{ref}$, $S_{wet}$, form factor, etc.).
*   `params`: Tunable parameters used in the empirical formulations.

### Example Console Execution

Run bare hull and cruciform validation against the USS Akron data:

```matlab
% Run simulation (generates tabular printout and validation comparison plots)
results = AirshipAero_v8('cruciform', false, 'uss_akron_test', 'uss_akron');

% Access specific results
rmse_lift = results.validation.fins.RMSE_CL;
disp(['Finned configuration Lift RMSE: ', num2str(rmse_lift)]);
```

---

## 📊 Validation & Results

The code validation utilizes wind-tunnel measurements from **NACA Technical Report 432** (for the USS Akron $1/40$-scale model) and reference data from **Zeppelin NT** (DeLaurier). 

### Validation Benchmark Summary

*   **Fineness Ratio ($\lambda$)**: $5.92$ (USS Akron), $5.12$ (Zeppelin NT)
*   **Aerodynamic Coefficients**: Dynamic lift ($C_L$), drag ($C_D$), and pitching moment ($C_M$) track experimental sweeps accurately, especially within the primary operational envelope ($-10^\circ \le \alpha \le 15^\circ$).
*   **Restoring Stability**: Successfully captures the destabilizing Munk moment on the bare hull and the restorative moment slope added by the fins.

---

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

---

## 📌 Citation

If you use this code or paper in your research, please cite:

```bibtex
@techreport{desai2026semiempirical,
  author      = {Desai, Vatsal and Pant, Rajkumar},
  title       = {An Improved Semi-Empirical Method for Aerodynamic Estimation of Airships},
  institution = {Indian Institute of Technology Bombay},
  year        = {2026},
  type        = {Research Article},
  doi         = {10.2514/6.2026-4044},
  url         = {https://arc.aiaa.org/doi/epdf/10.2514/6.2026-4044}
}
```
