"""CLI entry point delegating to the bundled native zhyd binary."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from zhyd._ffi import _environment_directories


def _is_script(path: Path) -> bool:
    try:
        with path.open("rb") as f:
            return f.read(2) == b"#!"
    except OSError:
        return True


def _find_binary() -> str:
    """Locate the native zhyd CLI binary."""
    if env_bin := os.environ.get("ZHYD_BIN"):
        return env_bin

    package_dir = Path(__file__).parent
    checkout_root = package_dir.parent.parent
    name = "zhyd.exe" if sys.platform == "win32" else "zhyd"

    bundled = package_dir / name
    built = checkout_root / "zig-out" / "bin" / name
    if bundled.exists() and built.exists():
        return str(built if built.stat().st_mtime >= bundled.stat().st_mtime else bundled)
    if bundled.exists():
        return str(bundled)
    if built.exists():
        return str(built)

    directories = _environment_directories("bin")
    for directory in directories:
        candidate = directory / name
        if candidate.is_file() and not _is_script(candidate):
            return str(candidate)

    msg = (
        f"zhyd binary not found: it is not bundled in the zhyd package ({bundled}) "
        f"and there is no native {name} in {', '.join(str(d) for d in directories)}. "
        "Build with 'zig build -Doptimize=ReleaseFast' or reinstall a zhyd wheel."
    )
    raise FileNotFoundError(msg)


def main() -> None:
    """Run the native zhyd CLI binary."""
    try:
        binary = _find_binary()
    except FileNotFoundError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)

    if sys.platform == "win32":
        try:
            sys.exit(subprocess.call([binary, *sys.argv[1:]]))
        except KeyboardInterrupt:
            sys.exit(130)
        except OSError as e:
            print(f"Error: failed to execute zhyd binary at {binary}: {e}", file=sys.stderr)
            sys.exit(1)
    else:
        try:
            os.execvp(binary, [binary, *sys.argv[1:]])
        except OSError as e:
            print(f"Error: failed to execute zhyd binary at {binary}: {e}", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    main()
