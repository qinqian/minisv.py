"""Offline build of the optional native extension. Never run target instructions here."""
import hashlib
import io
import os
import platform
import subprocess
import sys
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext

ROOT = Path(__file__).resolve().parent
DIGEST = "810f8a2b850941472745ec5f972f969d1bf882987bc3fa59af28d3b31bfef02b"
VARIANTS = {"avx2": ("AVX2", "-mavx2"), "sse41": ("SSE2", "-msse4.1")}


def unpack(folder):
    name = os.environ.get("MINIPOA_ARCHIVE")
    if not name or not Path(name).is_file():
        raise RuntimeError("Set MINIPOA_ARCHIVE to the minipoa v1.4.3 source tar.gz")
    data = Path(name).read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise RuntimeError("minipoa v1.4.3 archive SHA-256 mismatch")
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        archive.extractall(folder, filter="data")
    source = folder / "minipoa-1.4.3"
    subprocess.run(
        ["patch", "-p1", "--batch", "--fuzz=0", "-i", ROOT / "safety.patch"],
        cwd=source,
        check=True,
    )
    return source


class Build(build_ext):
    def build_extensions(self):
        if sys.platform != "linux" or platform.machine() != "x86_64":
            raise RuntimeError("minisv-poa requires native Linux x86-64")
        self.force = True
        with TemporaryDirectory() as tmp:
            temp = Path(tmp)
            source = unpack(temp)
            for ext in self.extensions:
                variant = ext.name.split(".")[-1].removeprefix("_")
                pyx = "cpu.pyx" if variant == "cpu" else "engine.pyx"
                cpp = temp / (variant + ".cpp")
                subprocess.run(
                    [
                        sys.executable,
                        "-m",
                        "cython",
                        "--cplus",
                        "-3",
                        "--module-name",
                        ext.name,
                        "-o",
                        cpp,
                        ROOT / pyx,
                    ],
                    check=True,
                )
                ext.sources = [str(cpp)]
                ext.extra_compile_args = [
                    "-O3",
                    "-std=c++17",
                    "-march=x86-64",
                    "-fvisibility=hidden",
                ]
                if variant != "cpu":
                    option, flag = VARIANTS[variant]
                    dest = temp / variant
                    subprocess.run(
                        [
                            "cmake",
                            "-S",
                            source,
                            "-B",
                            dest,
                            "-DCMAKE_BUILD_TYPE=Release",
                            "-DCMAKE_POSITION_INDEPENDENT_CODE=ON",
                            "-DCMAKE_C_FLAGS=-march=x86-64 -fvisibility=hidden",
                            "-DCMAKE_CXX_FLAGS=-march=x86-64 -fvisibility=hidden",
                            f"-DENABLE_{option}=ON",
                        ],
                        check=True,
                    )
                    subprocess.run(
                        ["cmake", "--build", dest, "--target", "minipoa", "-j", "2"],
                        check=True,
                    )
                    ext.include_dirs = [str(ROOT), str(source / "include")]
                    ext.extra_compile_args.extend(
                        [flag, "-DENABLE_" + option, "-fopenmp"]
                    )
                    ext.extra_objects = [str(dest / "lib" / "libminipoa.a")]
                    ext.extra_link_args = ["-fopenmp", "-lz"]
            super().build_extensions()


setup(
    ext_modules=[
        Extension("minisv_poa._" + kind, sources=[], language="c++")
        for kind in ("cpu", *VARIANTS)
    ],
    cmdclass={"build_ext": Build},
)
