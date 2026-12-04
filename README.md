# Kalman Filtering for Structural Dynamics

MATLAB tutorial examples for estimating structural responses, unknown forces, and mechanical parameters from noisy acceleration measurements. The accompanying tutorial is adapted from material by Prof. Eleni Chatzi and Dr. Vasilis Dertimanis.

The tutorial covers six filtering approaches through three structural configurations: a linear three-degree-of-freedom (3DOF) chain, a nonlinear single-degree-of-freedom (SDOF) Duffing oscillator, and a linear SDOF oscillator with unknown force, stiffness, and damping. It combines executable examples with explanations, equations, configuration figures, and comparisons against simulated truth.

**MATLAB scripts adaptation:** Charikleia Stoura  
**Original implementation author:** Vasilis Dertimanis
**Last updated:** 3 December 2026

## Algorithms and estimation tasks

| Algorithm | Physical configuration | Estimated quantities |
|---|---|---|
| Kalman filter (KF) | Linear 3DOF chain with known forces | Displacements and velocities |
| Augmented Kalman filter (AKF) | Same chain with unknown forces | States and forces in a joint augmented filter |
| Dual Kalman filter (DKF) | Same chain with unknown forces | States and forces in coupled filters |
| Extended Kalman filter (EKF) | Duffing oscillator with known force and parameters | Displacement and velocity, using model Jacobians |
| Unscented Kalman filter (UKF) | Same Duffing oscillator | Displacement and velocity, using sigma points |
| Dual unscented Kalman filter (DUKF) | Linear SDOF with unknown force and parameters | Displacement, velocity, force, stiffness, and damping |

All examples use acceleration observations. The simulated states, forces, and parameters provide reference values for assessing the estimates.

## Example configurations

### 1. Linear 3DOF chain: KF, AKF, and DKF

The governing equation is

$$
\mathbf{M}\ddot{\mathbf{q}}+
\mathbf{C}\dot{\mathbf{q}}+
\mathbf{K}\mathbf{q}=\mathbf{P}\mathbf{f},
\qquad
\mathbf{C}=0.02\mathbf{M}+0.0003\mathbf{K}.
$$

- Masses: $m_1=100 \mathrm{kg}, m_2=m_3=80 \mathrm{kg}$.
- Spring stiffnesses: $k_1=2\times10^5 \mathrm{N/m}, k_2=k_3=1.5\times10^5 \mathrm{N/m}$.
- Random forces act at DOFs 1 and 3; acceleration is measured at those DOFs.
- Sampling period: $T_\mathrm{s} = 0.005$ s.
- Structural parameters are known in all three filters.

The KF receives the force histories and estimates the six mechanical states. The AKF and DKF estimate the same states together with the two unknown force components. These cases share the same simulated dataset.

### 2. Duffing oscillator: EKF and UKF

The nonlinear equation of motion is

$$
m\ddot q+c\dot q+kq+k_{\mathrm{nl}}q^3=u(t).
$$

- Known parameters: $m = 100$ kg, $c = 20$ Ns/m, $k = 2000$ N/m, and $knl = 300$ N/m³.
- Known harmonic force: amplitude `1` N and frequency `2` Hz.
- Sampling period: $T_\mathrm{s} = 0.01$ s.
- Estimated states: displacement and velocity.

The cubic spring makes the physical model nonlinear. The EKF and UKF use the same model and measurements; their uncertainty propagation uses Jacobians and sigma points, respectively.

### 3. Linear SDOF with unknown force and parameters: dual UKF

The physical oscillator satisfies

$$
M\ddot q+C\dot q+Kq=f(t).
$$

- Known mass: `M = 30` kg.
- Simulated true stiffness: `K = 4e7` N/m.
- Simulated true damping: `C = 50000` Ns/m.
- Unknown random force and one acceleration measurement channel.
- Sampling period: `0.0005` s.
- Initial stiffness and damping estimates: `80%` of their true values.

One filter estimates the force, while the other estimates displacement, velocity, stiffness, and damping. In physical units, its augmented vector is

$$
\mathbf{z}=[q\;\dot q\;K\;C]^{\mathrm T}.
$$

Although the physical oscillator is linear, the products of unknown quantities, such as $Kq$ and $C\dot q$, make the augmented estimation model nonlinear. Recovery of the unknown quantities depends on the measurements, excitation, and assumed force and parameter models.

## Repository organization

| Location | Contents |
|---|---|
| `setup.m` | MATLAB path setup |
| `src/filters/` | Reusable filtering functions |
| `src/models/` | Structural models, observation functions, and Jacobians |
| `src/utils/` | Simulation and supporting functions |
| `examples/` | Three executable examples, one per configuration |
| `tutorials/` | Illustrated MATLAB Live Script |
| `docs/` | Presentation material, configuration figures, and PDF documentation |
| `results/` | Generated outputs, excluded from version control |
| `REFERENCES.md` | Background literature and implementation credits |

The example entry points are:

- `examples/example_01_linear_3dof.m`
- `examples/example_02_duffing_sdof.m`
- `examples/example_03_sdof_identification.m`

Keep reusable implementations in `src/` and call them from the examples and tutorial.

## Requirements

- MATLAB with the Live Editor to open the `.mlx` tutorial.
- The custom filter, model, and utility functions used by the examples.
- Any additional toolboxes required by those implementations; consult their original documentation.

**Tested MATLAB release and required toolboxes:** [add verified details]

Required helper functions include the six filter functions, the `cubicSpringHarmonic*` model and Jacobian functions, the `uncertainSDOF*` functions, `uncertainDOFForceStateMatrix`, `uncertainDOFFeedforwardMatrix`, `dlsimn`, and `rm`. Their definitions must be included or made available on the MATLAB path; the main demonstration script alone is insufficient.

## Getting started

1. Clone or download the repository.
2. Set the MATLAB current folder to the repository root.
3. Set up the path and open the tutorial:

```matlab
setup
open(fullfile('tutorials','Kalman_Filter_Examples.mlx'))
```

Run the tutorial sections from top to bottom. When running an individual filter, first run the setup and data-generation section for its configuration. The example scripts in `examples/` provide the corresponding executable workflows.

For repeatable random input histories, set a seed before generating the data, for example:

```matlab
rng(1,'twister')
```

Use the same generated record when comparing filters for a given configuration.

## Results

The examples plot simulated and estimated responses. Depending on the case, they also show force reconstructions, estimation errors, and convergence of stiffness and damping estimates. Black curves represent simulated truth; red curves represent estimates.

Numerical settings, noise covariance choices, and initialization are specified in the example code. Generated results belong in `results/`; configuration diagrams and selected teaching figures belong in `docs/`.

## Credits and references

The tutorial and teaching adaptation are prepared by Charikleia Stoura. Record verified original implementation credits in the source headers and `REFERENCES.md`, and retain any accompanying third-party notices. Algorithm references and implementation authorship should be documented separately.

## License

[Add the selected license and the corresponding `LICENSE` file. Retain the licensing terms associated with any third-party implementations.]
