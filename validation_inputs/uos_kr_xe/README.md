# UOS Kr/Xe topology validation input

`UOS.cif` is the pure-silica UOS framework distributed with the public
TuTraSt 2019 Materials Cloud archive (`materialscloud:2019.0011/v1`). Its CIF
header attributes the structure to the IZA Structure Commission database and
states that the coordinates were DLS76-optimized for pure SiO2.

The framework Lennard-Jones values are the RASPA2
`ExampleZeolitesForceField` TraPPE-zeo values (O: 53 K/3.30 A; Si: 22
K/2.30 A). Kr and Xe use the project probe contract (115 K/3.47 A and 221
K/4.10 A). All cross terms use Lorentz--Berthelot mixing and no electrostatics.

This is a rigid, neutral Lennard-Jones probe test. It is not an experimental
UOS diffusion benchmark, not MIP-203, and not a claim about flexible-framework
or finite-loading separation.
