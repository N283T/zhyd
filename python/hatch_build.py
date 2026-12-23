"""Custom build hook to compile Zig library and CLI binary during pip install."""

from __future__ import annotations

import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path
from typing import Any

from hatchling.builders.hooks.plugin.interface import BuildHookInterface

NATIVE_FILE_NAMES = ("libzhyd.dylib", "libzhyd.so", "zhyd.dll", "zhyd", "zhyd.exe")


class ZigBuildHook(BuildHookInterface):
    """Build hook that compiles the Zig library and CLI binary before packaging."""

    PLUGIN_NAME = "zig-build"

    def initialize(self, version: str, build_data: dict[str, Any]) -> None:
        """Build the Zig library and CLI binary, then copy them to the package directory.

        With ``ZHYD_NO_BUNDLE=1`` in the environment nothing is built or bundled and the
        wheel is pure Python (``py3-none-any``) for packagers shipping native artifacts
        separately (e.g. conda).
        """
        if os.environ.get("ZHYD_NO_BUNDLE") == "1":
            self._check_nothing_to_bundle(Path(self.root) / "zhyd")
            self.app.display_info("ZHYD_NO_BUNDLE=1: not bundling the Zig library and binary")
            return

        build_data["infer_tag"] = True

        python_dir = Path(self.root)
        root_dir = self._find_zig_root(python_dir)
        package_dir = python_dir / "zhyd"

        if sys.platform == "darwin":
            lib_name = "libzhyd.dylib"
        elif sys.platform == "win32":
            lib_name = "zhyd.dll"
        else:
            lib_name = "libzhyd.so"

        exe_name = "zhyd.exe" if sys.platform == "win32" else "zhyd"

        if sys.platform == "win32":
            lib_src = root_dir / "zig-out" / "bin" / lib_name
        else:
            lib_src = root_dir / "zig-out" / "lib" / lib_name
        exe_src = root_dir / "zig-out" / "bin" / exe_name

        lib_dst = package_dir / lib_name
        exe_dst = package_dir / exe_name

        needs_build = self._needs_build(lib_src, lib_dst) or self._needs_build(exe_src, exe_dst)
        if needs_build:
            self._build_zig(root_dir)

        self._copy_artifact(lib_src, lib_dst, "library")
        self._copy_artifact(exe_src, exe_dst, "CLI binary")
        if sys.platform != "win32":
            exe_dst.chmod(exe_dst.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)

        force_include = build_data.setdefault("force_include", {})
        force_include[str(lib_dst)] = f"zhyd/{lib_name}"
        force_include[str(exe_dst)] = f"zhyd/{exe_name}"

    def _check_nothing_to_bundle(self, package_dir: Path) -> None:
        present = [name for name in NATIVE_FILE_NAMES if (package_dir / name).exists()]
        if present:
            msg = (
                f"ZHYD_NO_BUNDLE=1, but {package_dir} contains {', '.join(present)} "
                "(copies made by an earlier build). Delete them and build again."
            )
            raise RuntimeError(msg)

    def _find_zig_root(self, python_dir: Path) -> Path:
        for candidate in (python_dir.parent, python_dir):
            if candidate.joinpath("build.zig").is_file() and candidate.joinpath("src").is_dir():
                return candidate
        msg = (
            "Zig source files were not found. Source installs require build.zig "
            "and src/ to be present in the source distribution."
        )
        raise FileNotFoundError(msg)

    def _needs_build(self, src: Path, dst: Path) -> bool:
        if not src.exists():
            return True
        if not dst.exists():
            return False
        return src.stat().st_mtime > dst.stat().st_mtime

    def _copy_artifact(self, src: Path, dst: Path, label: str) -> None:
        if not src.exists():
            msg = f"Zig build artifact not found: {src} ({label})"
            raise FileNotFoundError(msg)
        if not dst.exists() or src.stat().st_mtime > dst.stat().st_mtime:
            try:
                shutil.copy2(src, dst)
            except OSError as e:
                msg = f"Failed to copy {label} from {src} to {dst}"
                raise RuntimeError(msg) from e

    def _find_zig(self) -> list[str]:
        if shutil.which("zig"):
            return ["zig"]
        try:
            subprocess.run(
                [sys.executable, "-m", "ziglang", "version"],
                capture_output=True,
                check=True,
                timeout=10,
            )
            return [sys.executable, "-m", "ziglang"]
        except (subprocess.CalledProcessError, FileNotFoundError, subprocess.TimeoutExpired):
            return []

    def _build_zig(self, root_dir: Path) -> None:
        self.app.display_info("Building Zig library and CLI binary...")
        zig_cmd = self._find_zig()
        if not zig_cmd:
            msg = (
                "Zig compiler not found. Install Zig 0.17.1+ from "
                "https://ziglang.org/download/ or run: pip install ziglang"
            )
            raise RuntimeError(msg)
        try:
            subprocess.run(
                [*zig_cmd, "build", "-Doptimize=ReleaseFast"],
                cwd=root_dir,
                check=True,
                capture_output=True,
                text=True,
                timeout=600,
            )
            self.app.display_success("Zig library and CLI binary built successfully")
        except subprocess.CalledProcessError as e:
            msg = f"Zig build failed:\n{e.stderr}"
            self.app.display_error(msg)
            raise RuntimeError(msg) from e
        except subprocess.TimeoutExpired as e:
            msg = (
                "Zig build timed out after 600 seconds. "
                "Try building manually: cd <root> && zig build -Doptimize=ReleaseFast"
            )
            raise RuntimeError(msg) from e
