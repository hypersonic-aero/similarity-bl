# Theory

This section derives the equations that `simbl` solves. The derivation starts from the
compressible boundary-layer equations with an edge state that varies along the surface. It
goes through the Levy-Lees transformation to the locally similar ordinary differential
equations of the two equation families, and then to the first-order systems that the solver
integrates. Each step is shown, and the assumptions of each equation family are collected on
its overview page.

| Section | Contents |
|---|---|
| [Boundary Layer Equations](boundary_layer_equations/index.md) | Compressible laminar boundary-layer equations in 2D, 3D, on the infinite swept wing (quasi-3D) and on bodies of revolution, with their derivation from the Navier-Stokes equations |
| [Axisymmetric to 2D Transform (Mangler)](boundary_layer_equations/mangler.md) | Maps the axisymmetric boundary layer onto the planar Levy-Lees equations |
| [Similarity to Physical Coordinate Transform](similarity_to_physical_coordinate_transform/index.md) | Inverse of the Levy-Lees transformation, from $\eta$ to the wall distance $y$; $\xi$ by quadrature along a body; the wall-normal velocity of the mapped base flow |
| [Falkner-Skan](falkner_skan/index.md) | Planar boundary layer in Levy-Lees variables, local similarity, energy equation in $\Theta$ |
| [Falkner-Skan-Cooke](falkner_skan_cooke/index.md) | Infinite swept wing in Levy-Lees variables, local similarity, energy equation in $\Theta$ |
| [Wall Quantities](wall_quantities.md) | Skin friction, heat transfer, recovery factor and thicknesses of a similarity solution on a planar body, a sharp cone and an infinite swept wing |
| [Local Similarity Along A Body](local_similarity.md) | The local $\beta$ from an edge distribution, the first station, and what local similarity assumes |

simbl uses the Levy-Lees transformation throughout. The Illingworth-Stewartson transformation
is equivalent (same similarity variable, equations that differ only in the definition of the
pressure-gradient parameter) and is not used.
