from __future__ import annotations

import pathlib
import sys


sys.dont_write_bytecode = True
root = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "python"))

from tutrast_client import TutrastClient, TutrastError  # noqa: E402


def main() -> int:
    executable = pathlib.Path(sys.argv[1])
    client = TutrastClient(executable)
    help_result = client.run("workflow", ["--help"])
    assert help_result.returncode == 0
    assert "--cache-dir" in help_result.stdout
    assert help_result.command[0] == str(executable)
    try:
        client.run("not-a-command")
    except TutrastError as error:
        assert error.result.returncode == 2
        assert "unknown command" in error.result.stderr
    else:
        raise AssertionError("nonzero sTuTraSt exit did not raise TutrastError")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
