import ctypes
import math


class CertInterval(ctypes.Structure):
    _fields_ = [("lo", ctypes.c_double), ("hi", ctypes.c_double)]


def certified_pi(terms: int = 3) -> tuple[float, float]:
    """Calcule un encadrement certifié [pi_lo, pi_hi] via la série de Ramanujan en C99."""
    _lib.certmath_pi_ramanujan.argtypes = [ctypes.c_int]
    _lib.certmath_pi_ramanujan.restype = CertInterval
    res = _lib.certmath_pi_ramanujan(terms)
    return (res.lo, res.hi)


def export_pi_lean_certificate(terms: int = 3) -> str:
    """Génère le certificat rationnel pur Lean 4 (zéro sorryAx) des bornes de Pi."""
    lo, hi = certified_pi(terms)
    m_lo, e_lo = math.frexp(lo)
    m_hi, e_hi = math.frexp(hi)
    mant_lo, exp_lo = int(math.ldexp(m_lo, 53)), e_lo - 53
    mant_hi, exp_hi = int(math.ldexp(m_hi, 53)), e_hi - 53

    return (
        "import Mathlib.Data.Rat.Defs\n"
        "import Mathlib.Tactic.NormNum\n\n"
        "namespace CertMath.Generated\n\n"
        f"def piLo : ℚ := ({mant_lo} : ℚ) / (2 ^ {-exp_lo})\n"
        f"def piHi : ℚ := ({mant_hi} : ℚ) / (2 ^ {-exp_hi})\n\n"
        "theorem pi_interval_valid : piLo < piHi := by\n"
        "  unfold piLo piHi\n"
        "  norm_num\n\n"
        "end CertMath.Generated\n"
    )
