"""Compound-name clean-up for database lookups (offline).

Spreadsheets carry names PubChem's exact-match search does not know: Greek letters, an underscore
where a comma belongs, a missing space, two names in one cell. The functions here propose other
spellings of the *same* name. They never guess at chemistry: a rewrite that could turn one
compound into another (``phenylacetate`` is not ``phenyl acetate``) is not offered.
"""

from __future__ import annotations

import re
import unicodedata
from typing import List, Optional, Tuple

_GREEK = {
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "ζ": "zeta", "η": "eta",
    "θ": "theta", "κ": "kappa", "λ": "lambda", "μ": "mu", "ξ": "xi", "π": "pi", "σ": "sigma",
    "τ": "tau", "φ": "phi", "χ": "chi", "ψ": "psi", "ω": "omega", "Δ": "delta", "Ω": "omega",
    "ß": "beta",                                            # sharp s, a common stand-in for beta
}
_PUNCT = {**dict.fromkeys("‐‑‒–—−", "-"), **dict.fromkeys("′’‘´`", "'"), "″": "''", "”": "''", "“": "''"}
_TABLE = str.maketrans({**_GREEK, **_PUNCT})

_LOCANT_UNDERSCORE = re.compile(r"(\d'*)_(?=\d)")

# "<group>yl" + these words always names the same compound with or without the space.
_SPACED = re.compile(r"(?<=yl)(?=(?:alcohol|phosphate|diphosphate|triphosphate|sulfate|sulphate|"
                     r"glucoside|galactoside|rhamnoside|glucuronide)$)", re.I)
# Carboxylates are ambiguous ("phenylacetate" is a substituted acetic acid, "geranylacetate" an
# ester), so only groups that occur as the alcohol part of an ester are split.
_ESTER = re.compile(
    r"^(.*(?:umbelliferyl|coniferyl|cinnamyl|geranyl|neryl|linalyl|bornyl|menthyl|citronellyl|"
    r"farnesyl|terpinyl|phytyl|retinyl|cholesteryl))"
    r"(acetate|propionate|butyrate|isobutyrate|valerate|isovalerate|benzoate|palmitate|stearate|oleate|formate)$", re.I)

# "A (or B)". "or" must be followed by a space or a capital, so "X (oroxylin)" is left alone.
_ALTERNATIVE = re.compile(r"^(?P<a>.+?)\s*\(\s*[Oo][Rr](?:\s+|(?=[A-Z0-9]))(?P<b>.+)\)$")


def clean_name(name: str) -> str:
    """Spell out Greek letters, normalise dashes and primes, and turn ``3_4`` into ``3,4``."""
    s = unicodedata.normalize("NFC", str(name)).translate(_TABLE)
    s = _LOCANT_UNDERSCORE.sub(r"\1,", s)
    return re.sub(r"\s+", " ", s).strip()


def name_variants(name: str) -> List[Tuple[str, str]]:
    """Other spellings of ``name`` worth looking up, as ``(spelling, what changed)``.

    The original spelling is not included; an empty list means there is nothing to rewrite.
    """
    out: List[Tuple[str, str]] = []
    base = clean_name(name)
    if base != str(name).strip():
        out.append((base, "cleaned spelling"))
    spaced = _SPACED.sub(" ", base)
    if spaced == base:
        spaced = _ESTER.sub(r"\1 \2", base)
    if spaced != base:
        out.append((spaced, "added missing space"))
    return out


def split_alternatives(name: str) -> Optional[Tuple[str, str]]:
    """``"A (or B)"`` -> ``("A", "B")``; ``None`` when the text does not hold two names."""
    m = _ALTERNATIVE.match(clean_name(name))
    return (m["a"].strip(), m["b"].strip()) if m else None


__all__ = ["clean_name", "name_variants", "split_alternatives"]
