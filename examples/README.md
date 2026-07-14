# Runnable example catalogue

The examples deliberately distinguish physical public references from synthetic
equation and workflow fixtures.

| Scope | Command | Evidence level |
|---|---|---|
| Rigid zeolite | `run_nist_zeolite_y_benchmark.sh` | Public NIST adsorption reference |
| Rigid mixture transport | `run_reference_transport_validation.sh` | Published siliceous FAU model/NEMD comparison |
| Restrained-flexible MOF mixture | `run_reference_transport_validation.sh` | Published MEFMEQ H2/CH4 NEMD aggregate import |
| Mixture equations | `run_mixture_transport.sh` | Synthetic weak-competition regression |
| Direct transport adapter | `run_direct_transport.sh` | Synthetic matrix recovery and diagnostics |
| Multi-fidelity DAG | `run_multifidelity_workflow.sh` | Synthetic cache/orchestration workflow |
| Independent Kr/Xe paths | `run_kr_xe_pair.sh` | Synthetic path/topology regression; not MIP-203 |
| MIP-203 Kr/Xe | `run_mip203_kr_xe.sh ASSET_DIR` | Gated runner; requires external canonical assets |

`run_mip203_kr_xe.sh` refuses to substitute the bundled synthetic Kr/Xe grids.
The external directory must contain `MIP-203.cif`, `Kr.cube`, `Xe.cube`,
`basis.dat`, `TS_data.out`, `processes_300.dat`, and `convergence.csv`. A
successful execution is a candidate acceptance result; input hashes and source
provenance still need review before the canonical MIP-203 checklist item can be
closed.
