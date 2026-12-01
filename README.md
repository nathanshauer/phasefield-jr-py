# phasefield-jr-py: orthotropic extension

This project extends [Nathan Shauer's isotropic phasefield-jr-py](https://github.com/nathanshauer/phasefield-jr-py) to two-dimensional orthotropic elasticity and orientation-dependent fracture energy. It retains the centralized simulation workflow and the same four examples. Each example can now use orthotropic material properties and a rotation of the principal material axes. The original educational AT2 model is described in the [accompanying paper](https://doi.org/10.1016/j.advengsoft.2025.104013).


![3-point bending test with theta = 135](figures/ortho135.jpeg)

## Setup

Install Python and the dependencies:

```sh
python pip install numpy scipy matplotlib meshio
```

Meshes must be Gmsh `.msh` files. Place each mesh and its configuration in `gmshfiles/`. Named physical groups in the mesh identify boundary and reaction nodes. [ParaView](https://www.paraview.org/) can display the VTK results.

- **`config_simulations.py`**: defines all data structures (`SimulationConfig`, `MaterialParameters`, etc.) and the loader functions. It does **not** contain any simulation data itself.
- **`simulations/<name>.py`**: each file defines exactly one simulation through a module-level `CONFIG` variable.
- **`phasefieldjr.py`**: the phase-field solver. Its `main(config_name)` function loads the requested configuration, builds the mesh/material/BCs, and runs the staggered elasticity/phase-field scheme.
- **`gmshfiles/`**: .msh file for each example. 

To run any example, open a terminal, navigate to the project directory, and execute:

```sh
python phasefieldjr.py <example_file>
```
## New material parameters

The isotropic material used `E`, `nu`, and `Gc`. The orthotropic configuration uses:

| Parameter | Meaning |
| --- | --- |
| `E1`, `E2` | Young's moduli along material axes 1 and 2 |
| `nu12` | In-plane Poisson ratio; `nu21 = nu12 * E2 / E1` |
| `G12` | In-plane shear modulus |
| `Gc1`, `Gc2` | Principal critical strain energy release rates |
| `theta_deg` | Counterclockwise rotation in degrees from global x to material axis 1 (default 0) |
| `l0` | Phasefield length scale parameter |
| `material_type` | `plane_stress` |

The elastic constitutive matrix and fracture tensor are rotated by `theta_deg`. The reference fracture value is `Gref = sqrt(Gc1 * Gc2)`. The tensor weights the phasefield gradient term, while `Gref` contributes to the local term. The elastic stiffness is degraded by `(1 - phasefield)**2`.

**Convention in the supplied solver:** `Gc1` and `Gc2` are the critical strain energy release rate for crack propagation parallel to material axes 1 and 2, respectively. The fracture tensor has principal diagonal entries `Gc2**2/Gref` and `Gc1**2/Gref` because the phase-field gradient is normal to the crack path. Thus, a crack growing parallel to axis 1 has its normal along axis 2 and corresponds to `Gc1`; a crack growing parallel to axis 2 corresponds to `Gc2`. Loading, geometry, and elastic response also influence the observed crack path.

The current orthotropic elastic model supports plane stress. `plane_strain` works only for in-plane isotropic-equivalent constants. The isotropic limit is `E1 == E2`, `G12 == E1/(2*(1+nu12))`, and `Gc1 == Gc2`.

![3-point bending test with theta = 90](figures/ortho90.jpeg)

## The original four examples, now with orthotropy

1. **`example_1_simplebar`** — bar under tension. The isotropic analytical peak-stress reference is skipped for orthotropic material parameters.
2. **`example_2_notchedplate`** — single-edge notched plate under tension.
3. **`example_3_bendingtest`** — three-point bending test.
4. **`example_4_shear`** — notched plate under shear.

Each example retains its original test geometry and loading purpose, with material properties expressed through the new orthotropic fields. To compare orientations, change `theta_deg` in an example configuration while keeping its mesh, loads and other material parameters fixed. Run with `python phasefieldjr.py <example_name>`.

### Provided bending configuration

The supplied `example_3_bendingtest.py` uses `mesh_file='bendingortho.msh'`, `E1=E2=20.8`, `nu12=0.3`, `G12=8.0`, `Gc1=5.0e-4`, `Gc2=1.0e-3`, `l0=0.035`, `theta_deg=135`, and `material_type='plane_stress'`. Its boundary groups are `Left_ids` (x and y fixed), `Right_ids` (y fixed), and `Top_ids` (prescribed y displacement `-0.08`). Pseudo-time runs from 0 to 1 in steps of `0.01`; the prescribed displacement is multiplied by pseudo-time.

The vertical reaction is collected using `reaction_type='supports_y'`, which resolves the two support groups, and is plotted against displacement in `outputs/ex3_bendingtest_force_vs_u.png`. The configuration's comment saying the material axes coincide with x and y is inconsistent with `theta_deg=135`; the numerical tensors use **135 degrees**.

## Adding a configuration

Create `simulations/<name>.py` with a module-level `CONFIG`. Its material field can be written as:

```python
from config_simulations import SimulationConfig, MaterialParameters, BoundaryCondition, GraphConfig, ReactionConfig

CONFIG = SimulationConfig(
    name='New orthotropic simulation',
    mesh_file='newsim.msh',
    mesh_type='gmsh',
    material=MaterialParameters(
        E1=20.8,
        E2=20.8,
        nu12=0.3,
        G12=8.0, 
        Gc1=5.0e-4, 
        Gc2=1.0e-3,
        theta_deg=0,
        l0=0.035,
        length=8.0,
        material_type='plane_stress',
    ),
    boundary_conditions=[
        BoundaryCondition(
            name='left_id',
            node_filter='Left_ids',  # Gmsh physical group name
            bc_type=0,  
            xval=0.0,
            yval=0.0
        ),
        BoundaryCondition(
            name='right_id',
            node_filter='Right_ids',  # Gmsh physical group name
            bc_type=2,  
            xval=0.0,
            yval=0.0
        ),
        BoundaryCondition(
            name='top_id',
            node_filter='Top_ids',  # Gmsh physical group name
            bc_type=2,  
            xval=0.0,
            yval=-0.08  
        ),
    ],
    simulation_params={
        'dt': 0.01,
        'totaltime': 1.0,
        'maxsteps': int(1e5),
        'maxiter': 600,
        'stagtol': 1e-4,
    },
    output_base='outputs/newsim'
)
```

The new simulation will then be runnable with:

```sh
python phasefieldjr.py new_simulation
```
## Graph for analysis

To generate a force–displacement PNG, add `graph_config` and, for displacement-controlled loading, `reaction_config` inside `SimulationConfig`, as shown below. Choose `displacement_axis='x'` or `'y'`, set the output path and labels to match your units (no unit conversion is performed), and keep the output directory available. The horizontal axis uses the first nonzero prescribed displacement in that direction multiplied by pseudo-time; for y, its absolute value is plotted. The vertical axis sums the selected reaction component. The PNG is saved after the simulation finishes.

Set `reaction_type` to the physical-group name of the boundary whose reaction represents the test force, and `reaction_dof=0` for x or `1` for y. In Example 2, `bottom_ids_y` selects `Bottom_ids` with `reaction_dof=1` and `sign_factor=-1.0`; in Example 3, `supports_y` combines `Left_ids` and `Right_ids` with `reaction_dof=1` and `sign_factor=1.0`. For another geometry, use its own physical-group name; ensure that the selected nodes are correct and counted once, and choose the sign according to the reaction direction. For force-controlled loading, the graph uses applied force versus calculated displacement, so `reaction_config` is not used.

```python
# Inside SimulationConfig(...); bending example:
graph_config=GraphConfig(
    graph_type='force_vs_displacement',
    output_file='outputs/ex3_bendingtest_force_vs_u.png',
    x_label='u (mm)',
    y_label='Force (kN)',
    title='Force vs imposed u',
    displacement_axis='y',
),
reaction_config=ReactionConfig(
    reaction_type='supports_y',
    reaction_dof=1,
    sign_factor=1.0,
),
```

## Output and visualization

Every step writes an ASCII `.vtk` file with nodal `displacements` and `phasefield`; the filename is `output_base` plus the step index and `.vtk`. Open the sequence in ParaView and select `phasefield` to view the crack pattern. Configured plots are saved as PNG files, including stress versus time or reaction force versus displacement as in the isotropic examples.

The mesh resolution relative to `l0`, load increment, and staggered convergence settings affect numerical results. Damage irreversibility is not explicitly enforced by the supplied solver.

## Attribution

The base project and examples originate from [phasefield-jr-py](https://github.com/nathanshauer/phasefield-jr-py) by Nathan Shauer. Preserve the applicable MIT license and copyright notice when redistributing source files.
