"""Dependency-free subprocess interface for the sTuTraSt C++17 executable."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import subprocess
from typing import Iterable, Mapping


@dataclass(frozen=True)
class CommandResult:
    command: tuple[str, ...]
    returncode: int
    stdout: str
    stderr: str


class TutrastError(RuntimeError):
    def __init__(self, result: CommandResult):
        super().__init__(
            f"sTuTraSt exited with {result.returncode}: "
            f"{result.stderr.strip() or result.stdout.strip()}"
        )
        self.result = result


class TutrastClient:
    """Run sTuTraSt without a shell and preserve exact command provenance."""

    def __init__(self, executable: str | Path = "tutrast") -> None:
        self.executable = str(Path(executable))

    def run(
        self,
        command: str,
        arguments: Iterable[str | Path] = (),
        *,
        cwd: str | Path | None = None,
        environment: Mapping[str, str] | None = None,
        check: bool = True,
    ) -> CommandResult:
        if not command or command.startswith("-"):
            raise ValueError("command must be a named sTuTraSt subcommand")
        words = (self.executable, command, *(str(value) for value in arguments))
        completed = subprocess.run(
            words,
            cwd=None if cwd is None else str(cwd),
            env=None if environment is None else dict(environment),
            check=False,
            capture_output=True,
            text=True,
        )
        result = CommandResult(
            command=tuple(words),
            returncode=completed.returncode,
            stdout=completed.stdout,
            stderr=completed.stderr,
        )
        if check and result.returncode != 0:
            raise TutrastError(result)
        return result

    def workflow(
        self,
        manifest: str | Path,
        cache_directory: str | Path,
        output_prefix: str | Path,
        *,
        fail_fast: bool = False,
        cwd: str | Path | None = None,
    ) -> CommandResult:
        arguments: list[str | Path] = [
            "--manifest", manifest,
            "--cache-dir", cache_directory,
            "--output-prefix", output_prefix,
        ]
        if fail_fast:
            arguments.append("--fail-fast")
        return self.run("workflow", arguments, cwd=cwd)
