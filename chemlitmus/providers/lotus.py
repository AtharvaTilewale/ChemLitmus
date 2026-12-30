"""LOTUS provider (natural products with the organisms and papers they are reported in)."""

from __future__ import annotations

import re
from typing import Any, Dict, List, Optional

from chemlitmus.providers.base import CompoundRecord, Provider, _float, _int, same_name

_SEARCH = "https://lotus.naturalproducts.net/api/search/simple"
_ID_RE = re.compile(r"^LTS\d{7}$", re.I)


def _distinct(classes: Optional[str]) -> Optional[str]:
    """NPClassifier values are ``|``-joined and may repeat: ``Alkaloids|Alkaloids``."""
    return " | ".join(dict.fromkeys(classes.split("|"))) if classes else None


class LotusProvider(Provider):
    key = "lotus"
    name = "LOTUS"
    homepage = "https://lotus.naturalproducts.net"
    min_interval = 0.5

    def looks_like_id(self, query: str) -> bool:
        return bool(_ID_RE.match(query))

    def _search(self, query: str) -> List[Dict[str, Any]]:
        return (self._get(_SEARCH, {"query": query}) or {}).get("naturalProducts") or []

    def _to_record(self, m: Dict[str, Any], query: str) -> CompoundRecord:
        lid = m["lotus_id"]
        # {DOI: {taxonomy database: [{"organism_value": ...}]}}, with "." in the DOI stored as "$x$x$"
        refs = m.get("taxonomyReferenceObjects") or {}
        organisms = sorted({o["organism_value"] for by_db in refs.values() for entries in by_db.values()
                            for o in entries if o.get("organism_value")})
        extra = {
            "organisms": organisms[:20], "organism_count": len(organisms),
            "references": [doi.replace("$x$x$", ".") for doi in list(refs)[:20]], "reference_count": len(refs),
            "np_pathway": _distinct(m.get("chemicalTaxonomyNPclassifierPathway")),
            "np_superclass": _distinct(m.get("chemicalTaxonomyNPclassifierSuperclass")),
            "np_class": _distinct(m.get("chemicalTaxonomyNPclassifierClass")),
        }
        xrefs = {"wikidata": (m.get("wikidata_id") or "").rsplit("/", 1)[-1], "cas": m.get("cas")}
        names = [m.get("traditional_name"), m.get("iupac_name"), *(m.get("synonyms") or [])]
        names = [n for n in names if n]
        return CompoundRecord(
            source=self.key, source_id=lid, query=query, url=f"{self.homepage}/compound/lotus_id/{lid}",
            name=names[0] if names else None, synonyms=names[1:25],
            smiles=m.get("smiles"), inchi=m.get("inchi"), inchikey=m.get("inchikey"),
            formula=m.get("molecular_formula"), molecular_weight=_float(m.get("molecular_weight")),
            xlogp=_float(m.get("xlogp")), tpsa=_float(m.get("topoPSA")),
            hbd=_int(m.get("hBondDonorCount")), hba=_int(m.get("hBondAcceptorCount")),
            extra={k: v for k, v in extra.items() if v not in (None, "", [])},
            cross_refs={k: v for k, v in xrefs.items() if v},
        )

    def by_inchikey(self, inchikey: str) -> Optional[CompoundRecord]:
        return next((self._to_record(m, inchikey) for m in self._search(inchikey) if m.get("inchikey") == inchikey), None)

    def by_id(self, identifier: str) -> Optional[CompoundRecord]:
        lid = identifier.upper()
        return next((self._to_record(m, identifier) for m in self._search(lid) if m.get("lotus_id") == lid), None)

    def by_name(self, name: str) -> Optional[CompoundRecord]:
        """Exact name match only; the search also returns compounds that merely contain the text."""
        for m in self._search(name):
            if same_name(name, m.get("traditional_name"), m.get("iupac_name"), *(m.get("synonyms") or [])):
                return self._to_record(m, name)
        return None
