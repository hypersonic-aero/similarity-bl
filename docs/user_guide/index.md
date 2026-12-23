# Workflow

`simbl` solves a locally self-similar boundary layer at one station: define the physical
inputs, choose the solver options, run the solver, and read the result from its JSON
output file. Every step works from a TOML configuration with the `simbl` command line, or
from Python; the pages show both side by side in tabs.

## Schematic

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 320}}}%%
flowchart TB
  subgraph config["Configuration"]
    inputs["<b>Solver Inputs</b><br>one edge state<br>or<br>edge distribution<br>(local similarity)"]
    options["<b>Solver Options</b>"]
  end
  inputs --> run["<b>Run Solver</b>"]
  options --> run
  run --> output["<b>Output Files</b><br>profiles, wall quantities"]
  output -.-> map["<b>Map To Physical Space</b>"]

  classDef configuration fill:#3b82f626,stroke:#3b82f6,stroke-width:2px
  classDef solver fill:#f59e0b26,stroke:#f59e0b,stroke-width:2px
  classDef output fill:#10b98126,stroke:#10b981,stroke-width:2px
  classDef optional fill:#10b98110,stroke:#10b981,stroke-width:2px,stroke-dasharray:6 4
  class config,inputs,options configuration
  class run solver
  class output output
  class map optional
```

The dashed arrow marks the optional step.

## Steps

1. **Configuration**
    - [Solver Inputs](configuration/solver_inputs.md): the equation family, the edge state, the
      pressure gradient, the wall and the gas, given as one edge state or as an edge
      distribution
    - [Edge Distribution (Local Similarity)](configuration/edge_distribution.md): an edge
      distribution along a body, with $\xi$ by quadrature and the local $\beta$, one solve per
      station
    - [Solver Options](configuration/solver_options.md): the $\eta$ grid, the tolerances and the
      iteration limits
2. [Run Solver](run_solver.md): `simbl run` or `solve_similarity`, the profiles and how the
   solution was obtained
3. [Output Files](output_files/index.md): the JSON file, every key, and how to read it back; it
   holds the profiles and the wall quantities
    - [Wall Quantities](output_files/wall_quantities.md): $c_f$, $St$, $q_w$, $r$, $T_{aw}$ and the
      thicknesses of the solved profile
4. Optional: [Map To Physical Space](map_to_physical_space.md): $\eta \to y$, and the base flow
   on a structured grid

[MATLAB Usage](matlab_usage.md) shows the same steps from MATLAB.
