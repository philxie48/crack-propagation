# Phase Field Crack Propagation Simulation Suite

A comprehensive finite element method (FEM) implementation for simulating crack propagation using phase field modeling, supporting both pure mechanical and electro-mechanical driving forces.

![Overview: crack propagation without and with current](figures/overview.png)

*Notched 1 mm × 1 mm steel plate under shear (bottom clamped, top displaced by δ). **(a)** The crack (phase field φ → 1) kinks downward from the notch tip. **(b)** Stored elastic energy: released behind the crack, concentrated at its tip. **(c)** With an electric current injected above the notch and extracted below it, the current must flow around the crack and crowds at its tip. **(d)** The reaction force peaks at δ ≈ 12.6 µm and drops as the crack grows, while the voltage between the electrodes rises — an electrical signature of crack growth. Full field plots: [Without vs with current](#without-current-vs-with-current).*

## 📋 Overview

This repository provides two complementary crack propagation simulation approaches:

1. **Pure Mechanical Simulation** - Traditional phase field fracture mechanics
2. **Electro-Mechanical Simulation** - Coupled electrical-mechanical crack propagation

Both simulations use the same robust mesh generation system and implement advanced phase field modeling with penalty-based irreversibility constraints.

> **Status and known issues (Dec 2026)**
> - **Fixed:** the shape-function gradients used `J⁻¹` instead of `J⁻ᵀ` (∂N/∂x = J⁻ᵀ ∂N/∂ξ) in all solvers. Results and figures produced before this fix are not valid. A patch test now covers this: `python tests/test_shape_functions.py`.
> - **New (recommended) mechanical solver:** [`phase_field_staggered.py`](phase_field_staggered.py) — staggered alternate minimisation with a history field (irreversibility), tension/compression energy split (Amor or spectral), convergence check in every load step, and load–displacement output. Built on the tested core [`fe_core.py`](fe_core.py); see [Staggered solver](#-staggered-solver-recommended) below.
> - **Legacy:** `fem_crack_simulation_updated.py` (single linear solve per step with ad-hoc coupling blocks) and `fem_crack_simulation_newton_raphson.py` (inconsistent Jacobian, Δt-dependent penalty) are kept for reference only.
> - **With current:** `phase_field_staggered.py --current` solves the current flow through the cracking body at every load step (one-way coupling: the crack redirects the current; the current does not change the mechanics). See [Without vs with current](#without-current-vs-with-current).
> - **Open:** a two-way electro-mechanical coupling needs a physical mechanism (e.g. Joule heating → thermal expansion, or electromigration). The coupling terms in the legacy `electric_mechanical.py` (½ε₀|E|² energy, Gc − B·V²) are not physically grounded and are not used by the new solver.

## 🏗️ Simulation Workflow

### Step 1: Mesh Generation
```bash
python robust_crack_mesh.py
```

**Purpose**: Generates high-quality finite element meshes with pre-defined crack geometry
- **Output**: `robust_crack.msh` (GMSH format), `robust_crack.npz` (NumPy format)
- **Features**: Adaptive mesh refinement around crack tip, void representation in geometry
- **Crack Geometry**: 0.5 mm length × 8 μm width centered in 1.0×1.0 mm domain

### Step 2A: Pure Mechanical Simulation

⚡⚡⚡！！！For the iteration method, the previous code fem_crack_simulation_updated.py can't handle the nonlinear problem well, I now have update a new code fem_crack_simulation_newton_raphson.py focused on nonlinear problem iteration. Also there is a following code named fem_parallel_utils.py, where users can know the core number in CPU, which can be used in the solving for parallel computation. 

**Newton Raphson Iteration**
```bash
python fem_crack_simulation_newton_raphson.py
```

**Direct Stiffness Matrix**
```bash
python fem_crack_simulation_updated.py
```

**Purpose**: Simulates crack propagation driven by mechanical loading only
- **Input**: `robust_crack.npz` 
- **Workflow Documentation**: [`pure_mechanical.md`](pure_mechanical.md)
- **Algorithm**: Coupled mechanical-phase field system with penalty method
- **Loading**: Prescribed shear displacement at top boundary
- **Difference**: The direct method performs one linear solve per step (no convergence check); Newton-Raphson iterates on the nonlinear system but may fail to converge
- **Output**: Time series visualization of displacement, phase field, and strain energy

### Step 2B: Electro-Mechanical Simulation  

**Recommended:** `python phase_field_staggered.py --current` (staggered solver + current flow at every step, one-way coupling; see [Without vs with current](#without-current-vs-with-current)).

Legacy version:
```bash
python electric_mechanical.py
```

**Purpose**: Simulates crack propagation driven by combined electrical and mechanical forces
- **Input**: `robust_crack.msh`
- **Workflow Documentation**: [`electric-mechanical.md`](electric-mechanical.md) 
- **Algorithm**: 2-step solution (Electric → Mechanical+Phase field coupled)
- **Loading**: Current injection + mechanical displacement
- **Output**: Multi-field visualization (electric potential, displacement, energy density, phase field)

## 📁 Repository Structure

```
├── README.md                               # This file
├── robust_crack_mesh.py                    # Mesh generation system
├── fem_crack_simulation_updated.py         # Pure mechanical simulation (direct method)
├── fem_crack_simulation_newton_raphson.py  # Pure mechanical simulation (Newton-Raphson)
├── electric_mechanical.py                  # Electro-mechanical simulation  
├── pure_mechanical.md                      # Pure mechanical workflow documentation
├── electric-mechanical.md                  # Electro-mechanical workflow documentation
├── fem_parallel_utils.py                   # CPU cores detection 
├── fe_core.py                              # Tested P1 core: J⁻ᵀ gradients, vectorised assembly, Dirichlet elimination
├── phase_field_staggered.py                # Staggered AT2 solver: history field + energy split (recommended)
├── electric_conduction.py                  # Current flow through the cracking body (one-way coupling)
├── visualize.py                            # Field figures (mechanical, electric, force + voltage)
├── meshes.py                               # Structured / single-edge-notched meshes (no Gmsh needed)
├── benchmarks/miehe_sent.py                # Miehe et al. (2010) notched tension / shear benchmarks
└── tests/                                  # Patch tests, homogeneous-bar peak stress, irreversibility, FD checks
```

## 🧪 Staggered Solver (recommended)

```bash
python phase_field_staggered.py                     # shear test on robust_crack.npz
python phase_field_staggered.py --mode tension --split spectral --umax 1e-5 --nsteps 200
python benchmarks/miehe_sent.py tension             # or: shear
python phase_field_staggered.py --current           # same, plus current flow every step
python tests/test_fe_core.py; python tests/test_phase_field.py; python tests/test_electric.py   # or: python -m pytest tests
```

**Formulation** (plane strain, small strain; "hybrid" scheme of Ambati et al. 2015):

```
u-problem:    ∇ · [ g(φ) σ₀(ε) ] = 0,              g(φ) = (1 − φ)² + k
φ-problem:    −Gc l₀ ∇²φ + (Gc/l₀ + 2H) φ = 2H
history:      H(x, t) = max_{s ≤ t} ψ⁺(ε(x, s))    (irreversibility, Miehe et al. 2010)
split:        Amor (volumetric–deviatoric) or Miehe (spectral) ψ = ψ⁺ + ψ⁻
```

Each load step alternates u-solve → H update → φ-solve until the displacement residual, evaluated with the updated φ, is below `--tol` (relative to the reaction force). Output in `results/<case>/`: `load_displacement.csv` (reaction force per unit thickness, staggered iterations, residual, energies), `load_displacement.png`, `phase_field.png`, `fields.npz`.

**Verification** (`tests/`):
- patch tests: linear fields and linear displacements reproduced to machine precision on distorted meshes; rigid-body modes in the stiffness null space;
- homogeneous bar: peak stress matches the AT2 closed form σ_max = (9/16)·√(E·Gc / (3·l₀)) to < 0.1 %;
- irreversibility: H and φ do not decrease on unloading;
- reaction force equals the finite-difference derivative of the elastic energy with respect to the applied displacement;
- a converged staggered step satisfies both the u- and φ-equations;
- current flow: uniform-current strip reproduces V = j₀(L − x)/σ₀ and the Joule power I²R exactly; current in = current out; a longer crack raises the electrode voltage.

**Results (coarse benchmarks, l₀ = 15 µm, h = l₀/2 = 7.5 µm, spectral split, every load step converged to tol = 10⁻⁴):**

| Case | Mesh | Peak reaction | at δ | Wall time |
|---|---|---|---|---|
| Notched tension (`benchmarks/miehe_sent.py tension`) | 6 365 nodes | 0.747 kN/mm | 5.98 µm | 2 min |
| Notched shear (`benchmarks/miehe_sent.py shear`) | 12 261 nodes | 0.426 kN/mm | 10.0 µm | 59 min |
| Shear on `robust_crack.npz` (smoke test, Gc = 4 kN/m, l₀ = 12.5 µm, Amor) | 5 889 nodes | 470 kN/m | 12.6 µm | 24 min |

Tension: straight crack, brutal failure in a single step (307 staggered iterations). Shear: the crack curves from the notch tip towards the bottom-right corner, as in Miehe et al. (2010). The serrations after the peak come from the coarse load increments and mesh; these are not yet converged studies (next: refine h and Δδ, and compare quantitatively with the published curves).

| | |
|---|---|
| ![tension](results/miehe_tension_spectral/load_displacement.png) | ![tension phase field](results/miehe_tension_spectral/phase_field.png) |
| ![shear](results/miehe_shear_spectral/load_displacement.png) | ![shear phase field](results/miehe_shear_spectral/phase_field.png) |

### Without current vs with current

Shear test on `robust_crack.npz` (E = 210 GPa, ν = 0.3, Gc = 4 kN/m, l₀ = 12.5 µm, Amor split, 250 steps to δ = 25 µm, all converged, 38 min):

```bash
python phase_field_staggered.py --mode shear --current --umax 2.5e-5 --nsteps 250 --out results/robust_crack_shear_amor
```

**Without current**: displacement, phase field, stored elastic energy density g(φ)ψ and deformed shape. The crack kinks downward from the notch tip (peak 470 kN/m at δ = 12.6 µm) and separates the specimen at δ ≈ 22.9 µm, after which the upper block moves rigidly and the stored energy is released.

![mechanical fields](results/robust_crack_shear_amor/fields_mechanical.png)

**With current** (σ₀ = 8.7 MS/m, j₀ = 10⁸ A/m² in through the left edge above the notch, out below it, right edge grounded, all other boundaries and the crack faces insulated): the current has to go around the notch and crowds at the crack tip, where the current density and Joule heating peak. As the crack grows, the current is pushed around it.

![electric fields](results/robust_crack_shear_amor/fields_electric.png)

The voltage between the two electrodes is a non-destructive measure of crack growth: it stays at ≈ 16.4 mV while the specimen is intact, starts rising when the crack initiates (18.9 mV at the force peak) and doubles to 34.7 mV just before separation. After separation (last row) the only remaining path between the electrodes runs through the grounded right edge, so the jump to 98 mV is an artefact of the boundary conditions.

![force and voltage](results/robust_crack_shear_amor/electric_response.png)

The coupling is **one-way**: the mechanical fields are identical with and without current. Peak Joule heating density at the crack tip is ~10¹¹ W/m³; whether this matters mechanically requires a thermal model (two-way coupling, not implemented).

**Mesh requirement:** the element size along the *whole* crack path must be h ≲ l₀/2. `robust_crack.npz` (l₀ = 12.5 µm) is refined at the notch tip only (≈ 11–17 µm ahead of it), so results on it are a smoke test, not converged; use `meshes.sent_mesh` or refine the Gmsh mesh along the expected path.

## 🔧 Technical Specifications

### Material Properties
- **Steel-like material**: E = 210 GPa, ν = 0.3, ρ = 7380 kg/m³
- **Fracture energy**: Gc = 4000 N/m
- **Length scale**: l₀ = 12.5 μm
- **Body force**: Gravity (72.4×10³ N/m³ downward)

### Numerical Parameters
- **Element type**: 3-node linear triangles
- **Time step**: Δt = 1.0 s (quasi-static)
- **Integration**: 3-point Gauss quadrature
- **Solver**: Direct sparse (UMFPACK)
- **Solution Method**: Single linear solve per step (direct) or Newton-Raphson

### Boundary Conditions

#### Mechanical (Both Simulations)
- **Bottom edge**: Fixed displacement (u = 0)
- **Top edge**: Prescribed shear (uₓ = 1×10⁻⁵t mm, uᵧ = 0)
- **Left/Right edges**: Stress-free with minimal rigid body constraints

#### Electrical (Electro-Mechanical Only)
- **Left edge (above crack)**: Current injection (j₀ = 1×10⁸ A/m²)
- **Left edge (below crack)**: Current extraction (-j₀)
- **Right edge**: Ground (V = 0)
- **Top/Bottom edges**: Insulated (∂V/∂n = 0)

## 🚀 Quick Start

### Prerequisites
```bash
pip install numpy scipy matplotlib gmsh meshio
```

### Basic Usage

1. **Generate mesh**:
   ```bash
   python robust_crack_mesh.py
   ```
   This creates `robust_crack.msh` and `robust_crack.npz` files.

2. **Run mechanical simulation**:

   **Newton Raphson Iteration(more accurate for non linear solving)**
   newly updated newton raphson method focusing on nonlinear iteration
   test CPU cores for comming testing 
   ```bash
   python fem_parallel_utils.py
   ```

    ```bash
    python fem_crack_simulation_newton_raphson.py
    ```
    at line 68 self.n_cores = 12 (default number) you can replace 12 with your preference
      
   -------------------------------------------------------
   **Direct Stiffness Matrix**
   ```bash
   python fem_crack_simulation_updated.py
   ```
   Results saved in same directory with the excution code.

4. **Run electro-mechanical simulation**:
   ```bash
   python electric_mechanical.py
   # Select: 1 (test mode) or 2 (full simulation)
   ```
   Results saved as `electric_fem_step_*.png` files.

## 📊 Output and Visualization

### Pure Mechanical Simulation
- **Displacement magnitude** (μm)
- **Phase field** (crack damage indicator, φ ∈ [0,1])
- **Strain energy density** (J/m³, log scale)
- **Combined displacement + crack visualization**

### Electro-Mechanical Simulation  
- **Electric potential** (V)
- **Displacement magnitude** (μm)
- **Total energy density** (mechanical + electrical, J/m³)
- **Phase field evolution** (φ ∈ [0,1])

## 🧮 Mathematical Framework

### Phase Field Evolution
Both simulations solve the AT2 phase field equation (degradation g(φ) = (1−φ)²) with a penalty term for irreversibility (φ̇ ≥ 0):

```
Gc l₀ ∇²φ − (Gc/l₀) φ + 2(1−φ) ψ(ε) − (η/Δt) ⟨φ̇⟩₋ = 0
```

**Pure Mechanical**: ψ(ε) = elastic energy density  
**Electro-Mechanical**: ψ(ε) + W(E) = elastic + electric energy density

### Mechanical Equilibrium
Degraded elasticity with phase field coupling:
```
∇ · [g(φ) σ(ε)] + b = 0
g(φ) = (1-φ)² + k    (degradation function)
```

### Electric Potential (Electro-Mechanical)
Degraded conductivity equation:
```
∇ · [σ(φ) ∇V] = 0
σ(φ) = h(φ) σ₀    (degraded conductivity)
```

## ⚡ Performance Features

- **Optimized matrix assembly** with vectorized operations
- **Sparse matrix storage** (CSR format)
- **Efficient boundary condition enforcement**
- **Removed artificial stress concentrations** through proper constraint handling
- **Typical performance**: ~15 seconds per time step (5889 nodes, 17667 DOFs)

## 🔬 Key Features

### Mesh Quality
- **Adaptive refinement**: 5 μm elements at crack tip
- **Smooth transitions**: 10 μm → 25 μm element progression  
- **Crack void representation**: Direct geometric modeling (no artificial φ = 1 regions)
- **High aspect ratio handling**: Robust for thin crack geometry

### Physical Accuracy
- **Irreversibility constraint**: φ̇ ≥ 0 enforced via penalty method
- **Energy balance**: Conservative energy treatment
- **Stress-free crack surfaces**: Natural boundary conditions
- **Proper rigid body constraints**: Minimal artificial constraints

### Numerical Stability
- **Penalty method**: Irreversibility penalty (η = 4×10⁶; to be replaced by a history field, see Status above)
- **Residual stiffness**: Prevents singularity (k = 1×10⁻⁶)
- **Phase field bounds**: φ ∈ [0,1] enforced
- **Mesh-independent crack representation**

## 📚 Documentation

- **[`pure_mechanical.md`](pure_mechanical.md)**: Complete mathematical formulation for pure mechanical simulation
- **[`electric-mechanical.md`](electric-mechanical.md)**: Complete formulation for electro-mechanical coupling
- **Code comments**: Extensive inline documentation linking implementation to theory

## 🔧 Customization

### Simulation Parameters
Edit material properties, time steps, and simulation duration in the respective simulation files:
- `fem_crack_simulation_newton_raphson.py` (lines 43-83)
- `fem_crack_simulation_updated.py` (lines 36-56)
- `electric_mechanical.py` (lines 37-74)

### Mesh Parameters  
Modify crack geometry and mesh refinement in:
- `robust_crack_mesh.py` (lines 15-28)

### Loading Conditions
Adjust boundary conditions in the `apply_boundary_conditions()` methods of each simulation.

## 🐛 Troubleshooting

### Common Issues
1. **Missing mesh files**: Run `robust_crack_mesh.py` first
2. **Memory issues**: Reduce simulation time or mesh density
3. **Solution problems**: Check time step size and penalty parameters (no convergence issues with direct method)
4. **Performance**: Use test mode first (10 steps vs 2000+ steps)

### Performance Optimization
- **Matrix warnings**: Normal for LIL matrix operations during assembly
- **Step timing**: ~15s per step is expected for high-resolution mesh
- **Memory usage**: ~2-3 GB for typical simulation

## 📄 Citation

If you use this code in your research, please cite:

```bibtex
@software{phase_field_crack_simulation,
  title={crack-propagation},
  author={[philxie48]},
  year={2025},
  url={https://github.com/philxie48/crack-propagation}
}
```

## 📜 License

MIT license

## 🤝 Contributing

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Commit your changes (`git commit -m 'Add amazing feature'`)
4. Push to the branch (`git push origin feature/amazing-feature`)
5. Open a Pull Request

## 📞 Support

- **Issues**: Use GitHub Issues for bug reports and feature requests
- **Documentation**: Refer to the detailed workflow files (`pure_mechanical.md`,`electric-mechanical.md`)


---

**Keywords**: Phase field modeling, Crack propagation, Finite element method, Electro-mechanical coupling, Fracture mechanics, Computational materials science
