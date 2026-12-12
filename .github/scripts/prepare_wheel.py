"""Bundle the Windows OpenMP runtime and retag the single repaired wheel."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path


def bundle_openmp(wheel):
    prefix = Path(os.environ["CONDA_PREFIX"])
    record, = (prefix / "conda-meta").glob("llvm-openmp-*.json")
    package = json.loads(record.read_text(encoding="utf-8"))
    cache = Path(package.get("extracted_package_dir") or package["link"]["source"])
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, "-m", "wheel", "unpack", "-d", tmp,
                        str(wheel)], check=True)
        root, = Path(tmp).iterdir()
        bindir = root / "opensees/bin"
        if not (bindir / "OpenSeesRT.dll").is_file():
            raise RuntimeError("Expected opensees/bin/OpenSeesRT.dll in Windows wheel")
        shutil.copyfile(prefix / "Library/bin/libomp.dll", bindir / "libomp.dll")
        licenses = next(root.glob("*.dist-info")) / "licenses"
        licenses.mkdir(exist_ok=True)
        shutil.copyfile(cache / "info/licenses/openmp/LICENSE.TXT",
                        licenses / "LLVM-OpenMP-LICENSE.txt")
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
        bundle_openmp(wheels[0])
    subprocess.run([sys.executable, "-m", "wheel", "tags", "--remove",
                    "--python-tag=cp310.cp311.cp312.cp313", "--abi-tag=none",
                    str(wheels[0])], check=True)


if __name__ == "__main__":
    main()
