"""COCONUT provider (COlleCtion of Open Natural prodUcTs, public search API)."""

from __future__ import annotations

import re
from typing import Any, Dict, List, Optional

from chemlitmus.providers.base import CompoundRecord, Provider, same_name, structure_fields

_SEARCH = "https://coconut.naturalproducts.net/api/search"
_ID_RE = re.compile(r"^CNP\d{7}(\.\d+)?$", re.I)


class CoconutProvider(Provider):
    key = "coconut"
    name = "COCONUT"
    homepage = "https://coconut.naturalproducts.net"
    min_interval = 0.5

    def looks_like_id(self, query: str) -> bool:
        return bool(_ID_RE.match(query))

    def _search(self, query: str, kind: str = "", limit: int = 10) -> List[Dict[str, Any]]:
        data = self._post(_SEARCH, {"type": kind, "query": query, "limit": limit})
        return ((data or {}).get("data") or {}).get("data") or []

    def _to_record(self, m: Dict[str, Any], query: str) -> CompoundRecord:
        cid = m["identifier"]
        extra = {k: m.get(k) for k in ("annotation_level", "organism_count", "citation_count", "geo_count", "collection_count")}
        return CompoundRecord(
            source=self.key, source_id=cid, query=query, url=f"{self.homepage}/compounds/{cid}",
            name=m.get("name") or m.get("iupac_name") or None,
            synonyms=[m["iupac_name"]] if m.get("name") and m.get("iupac_name") else [],
            # The search API returns SMILES only; the rest is computed from it with RDKit
            smiles=m.get("canonical_smiles"), **structure_fields(m.get("canonical_smiles")),
            extra={k: v for k, v in extra.items() if v is not None},
        )

    def by_inchikey(self, inchikey: str) -> Optional[CompoundRecord]:
        for m in self._search(inchikey, "inchikey"):
            rec = self._to_record(m, inchikey)
            if rec.inchikey == inchikey:
                return rec
        return None

    def by_id(self, identifier: str) -> Optional[CompoundRecord]:
        """``CNP0148705.1`` is one stereoisomer; ``CNP0148705`` means the parent, ``.0``."""
        want = identifier.upper() if "." in identifier else f"{identifier.upper()}.0"
        for m in self._search(want.split(".")[0], limit=50):
            if m.get("identifier") == want:
                return self._to_record(m, identifier)
        return None

    def by_name(self, name: str) -> Optional[CompoundRecord]:
        """Exact name match only: the text search ranks derivatives of a compound above it."""
        hits = [m for m in self._search(name, limit=50) if same_name(name, m.get("name"), m.get("iupac_name"))]
        return self._to_record(max(hits, key=lambda m: m.get("annotation_level") or 0), name) if hits else None
