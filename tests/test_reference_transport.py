import copy
import importlib.util
import json
import sys
from pathlib import Path


root = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "validate_reference_transport", root / "scripts" / "validate_reference_transport.py"
)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)

dataset = json.loads(
    (root / "tests" / "fixtures" / "reference_transport" / "public_cases.json").read_text()
)
results = module.validate_dataset(dataset)
assert len(results) == 2
assert {result["framework_mode"] for result in results} == {
    "rigid", "restrained_flexible"
}
assert all(result["status"] == "passed" for result in results)

bad = copy.deepcopy(dataset)
bad["cases"][0]["checks"][0]["candidate"] *= 10.0
assert module.validate_dataset(bad)[0]["status"] == "failed"
