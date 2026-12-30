"""ChemSpider provider (RSC Compounds API v1). Needs the user's own API key.

A search is asynchronous: POST a filter, poll its status, fetch the record ids, then the records.
One lookup therefore costs at least four calls of the key's quota; found records are cached.
"""

from __future__ import annotations

import re
import time
from typing import Any, Dict, List, Optional

from chemlitmus.config import settings
from chemlitmus.providers.base import CompoundRecord, Provider, ProviderError, _float, same_name, structure_fields

_BASE = "https://api.rsc.org/compounds/v1"
_FIELDS = ["SMILES", "Formula", "MolecularWeight", "MonoisotopicMass", "CommonName", "ReferenceCount", "DataSourceCount", "PubMedCount"]
_ID_RE = re.compile(r"^CSID:?\s*(\d+)$", re.I)
_PENDING = {"processing", "created", "queued", "pending"}
_MAX_RECORDS = 20


class ChemSpiderProvider(Provider):
    key = "chemspider"
    name = "ChemSpider"
    homepage = "https://www.chemspider.com"
    min_interval = 0.34
    poll_interval = 0.5
    max_polls = 20

    @classmethod
    def unavailable_reason(cls) -> Optional[str]:
        key = settings.chemspider_api_key
        if key is None or not key.get_secret_value().strip():
            return "needs an API key: get one at https://developer.rsc.org and set CHEMLITMUS_CHEMSPIDER_API_KEY"
        return None

    def _headers(self) -> Dict[str, str]:
        reason = self.unavailable_reason()
        if reason:
            raise ProviderError(f"{self.name} {reason}")
        return {"apikey": settings.chemspider_api_key.get_secret_value().strip()}

    def _http_error(self, status: int) -> str:
        if status in (401, 403):
            return f"{self.name}: HTTP {status}, the API key was rejected (check CHEMLITMUS_CHEMSPIDER_API_KEY)"
        return super()._http_error(status)

    def looks_like_id(self, query: str) -> bool:
        return bool(_ID_RE.match(query))

    def _filter(self, kind: str, body: Dict[str, Any]) -> List[int]:
        """Run one search to completion and return the matching record ids."""
        qid = (self._post(f"{_BASE}/filter/{kind}", body) or {}).get("queryId")
        if not qid:
            raise ProviderError(f"{self.name}: search was not accepted")
        for _ in range(self.max_polls):
            status = str((self._get(f"{_BASE}/filter/{qid}/status") or {}).get("status") or "")
            if status.lower() == "complete":
                return (self._get(f"{_BASE}/filter/{qid}/results") or {}).get("results") or []
            if status.lower() not in _PENDING:
                raise ProviderError(f"{self.name}: search ended with status {status or 'unknown'!r}")
            time.sleep(self.poll_interval)
        raise ProviderError(f"{self.name}: search did not finish in time")

    def _records(self, ids: List[int], query: str) -> List[CompoundRecord]:
        if not ids:
            return []
        data = self._post(f"{_BASE}/records/batch", {"recordIds": ids[:_MAX_RECORDS], "fields": _FIELDS})
        return [self._to_record(m, query) for m in (data or {}).get("records") or []]

    def _to_record(self, m: Dict[str, Any], query: str) -> CompoundRecord:
        csid = str(m["id"])
        fields = structure_fields(m.get("smiles"))       # the API returns no InChIKey; computed with RDKit
        fields["molecular_weight"] = _float(m.get("molecularWeight")) or fields.get("molecular_weight")
        fields["monoisotopic_mass"] = _float(m.get("monoisotopicMass")) or fields.get("monoisotopic_mass")
        extra = {"reference_count": m.get("referenceCount"), "data_source_count": m.get("dataSourceCount"), "pubmed_count": m.get("pubMedCount")}
        return CompoundRecord(
            source=self.key, source_id=csid, query=query, url=f"{self.homepage}/Chemical-Structure.{csid}.html",
            name=m.get("commonName") or None, smiles=m.get("smiles") or None, **fields,
            extra={k: v for k, v in extra.items() if v is not None},
        )

    def by_inchikey(self, inchikey: str) -> Optional[CompoundRecord]:
        return next((r for r in self._records(self._filter("inchikey", {"inchikey": inchikey}), inchikey) if r.inchikey == inchikey), None)

    def by_id(self, identifier: str) -> Optional[CompoundRecord]:
        m = _ID_RE.match(identifier.strip())
        csid = m.group(1) if m else identifier.strip()
        if not csid.isdigit():
            return None
        return next(iter(self._records([int(csid)], identifier)), None)

    def by_name(self, name: str) -> Optional[CompoundRecord]:
        """Several compounds can share a name: prefer the one *called* that, then the most
        referenced, and report how many matched in ``extra['name_matches']``."""
        ids = self._filter("name", {"name": name, "orderBy": "referenceCount", "orderDirection": "descending"})
        recs = self._records(ids, name)
        if not recs:
            return None
        best = max(recs, key=lambda r: (same_name(name, r.name), r.extra.get("reference_count") or 0))
        if len(ids) > 1:
            best.extra["name_matches"] = len(ids)
        return best
