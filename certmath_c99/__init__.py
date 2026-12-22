"""
certmath-c99: Native C99/OpenMP Certified Numerical Solvers (IEEE-754).
Author: Mohamed Ghali (ORCID: 0009-0006-3364-5341)
"""

import os
import subprocess

__version__ = "1.1.0"
__author__ = "Mohamed Ghali"
__orcid__ = "0009-0006-3364-5341"

SRC_DIR = os.path.join(os.path.dirname(__file__), "src")
ENGINES = ["mbc_cert.c", "linear_cert.c", "zeta_cert.c", "goldbach_v8_cert.c"]

def list_sources():
    """Return paths to the embedded C99/OpenMP certified solver sources."""
    return {name: os.path.join(SRC_DIR, name) for name in ENGINES}

def compile_engines(output_dir="."):
    """Compile all embedded C99/OpenMP engines with IEEE-754 rounding flags."""
    os.makedirs(output_dir, exist_ok=True)
    binaries = {}
    for src in ENGINES:
        src_path = os.path.join(SRC_DIR, src)
        bin_name = src.replace(".c", "")
        out_path = os.path.join(output_dir, bin_name)
        cmd = ["gcc", "-O3", "-frounding-math", "-fopenmp", src_path, "-o", out_path, "-lm"]
        subprocess.run(cmd, check=True)
        binaries[bin_name] = out_path
    return binaries
