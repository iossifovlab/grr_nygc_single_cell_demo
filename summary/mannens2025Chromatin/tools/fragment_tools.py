"""Compile the study's small native BGZF processing programs."""

from pathlib import Path
import subprocess
import sysconfig

import pysam


def compile_htslib(source, output):
    package = Path(pysam.__file__).parent
    lib_python = Path(sysconfig.get_config_var("LIBDIR"))
    library = next(package.glob("libchtslib.*.so"))
    subprocess.run(
        [
            "g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-pthread",
            "-I", str(package / "include" / "htslib"), str(source),
            str(library), "-L", str(lib_python),
            f"-lpython{sysconfig.get_python_version()}", f"-Wl,-rpath,{lib_python}",
            "-o", str(output),
        ],
        check=True,
    )
    return output
