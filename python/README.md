# Python interface

`tutrast_client.py` is a dependency-free, subprocess-based interface to the
C++17 executable. It never invokes a shell, so paths and user values are passed
as exact argument tokens. The returned immutable `CommandResult` records the
exact command, status, stdout, and stderr; nonzero exits raise `TutrastError` by
default.

```python
from pathlib import Path
from tutrast_client import TutrastClient

client = TutrastClient(Path("build/tutrast"))
client.workflow(
    manifest="campaign/workflow_tasks.csv",
    cache_directory="campaign/.cache",
    output_prefix="campaign/results/run",
)
```

Every C++ subcommand is available through `client.run(...)`:

```python
result = client.run("diffusion", [
    "--states", "network_states.csv",
    "--edges", "network_edges.csv",
    "--output-prefix", "results/Kr_300K",
])
```

This wrapper does not reimplement scientific logic or parse results into an
unqualified `D`. Read the versioned JSON schemas and typed result files. Python
is optional and is not a build or runtime dependency of the C++ core.
