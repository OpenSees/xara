"""Bundle the Windows oneTBB runtime and retag the single repaired wheel."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path


def verify_windows_runtime(bindir):
    runtime = bindir / "OpenSeesRT.dll"
    output = subprocess.check_output(
        ["dumpbin", "/nologo", "/dependents", str(runtime)], text=True, errors="replace"
    )
    imports = {word for word in output.lower().split() if word.endswith(".dll")}
    if "tbb12.dll" not in imports:
        raise RuntimeError(f"{runtime.name} does not import tbb12.dll:\n{output}")
    forbidden = ("libomp", "libiomp", "libgomp", "vcomp", "mkl_", "libmkl_")
    bundled = {path.name.lower() for path in bindir.glob("*.dll")}
    unexpected = sorted(name for name in imports | bundled if name.startswith(forbidden))
    if unexpected:
        raise RuntimeError(f"Unexpected OpenMP or dynamic MKL libraries: {unexpected}")


def bundle_tbb(wheel):
    prefix = Path(os.environ["CONDA_PREFIX"])
    # Match the runtime package, excluding tbb-devel.
    record, = (prefix / "conda-meta").glob("tbb-[0-9]*.json")
    package = json.loads(record.read_text(encoding="utf-8"))
    cache = Path(package.get("extracted_package_dir") or package["link"]["source"])
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, "-m", "wheel", "unpack", "-d", tmp,
                        str(wheel)], check=True)
        root, = Path(tmp).iterdir()
        bindir = root / "opensees/bin"
        if not (bindir / "OpenSeesRT.dll").is_file():
            raise RuntimeError("Expected opensees/bin/OpenSeesRT.dll in Windows wheel")
        shutil.copyfile(prefix / "Library/bin/tbb12.dll", bindir / "tbb12.dll")
        verify_windows_runtime(bindir)
        licenses = next(root.glob("*.dist-info")) / "licenses"
        shutil.copytree(cache / "info/licenses", licenses / "oneTBB")
        # Rebuild RECORD before retagging and hashing the artifact.
        subprocess.run([sys.executable, "-m", "wheel", "pack", "-d", str(wheel.parent),
                        str(root)], check=True)


def main():
    wheels = list(Path("wheelhouse").glob("*.whl"))
    assert len(wheels) == 1, f"Expected one repaired wheel: {wheels}"
    with zipfile.ZipFile(wheels[0]) as archive:
        # Explicit extension filenames indicate a Python ABI-dependent wheel.
        extensions = [n for n in archive.namelist()
                      if n.endswith(".pyd") or ".cpython-" in n or ".abi3." in n]
        if extensions:
            raise RuntimeError(f"Cannot use ABI-independent tags: {extensions}")
    subprocess.run([sys.executable, "-m", "pip", "install", "wheel"], check=True)
    if os.environ["RUNNER_OS"] == "Windows":
        bundle_tbb(wheels[0])
    subprocess.run([sys.executable, "-m", "wheel", "tags", "--remove",
                    "--python-tag=cp310.cp311.cp312.cp313", "--abi-tag=none",
                    str(wheels[0])], check=True)


if __name__ == "__main__":
    main()
