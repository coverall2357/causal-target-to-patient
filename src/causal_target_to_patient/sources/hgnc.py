"""Fetch gene names and synonyms from the HGNC REST API, with a JSON cache.

Endpoint: https://rest.genenames.org/fetch/symbol/<SYMBOL> (JSON when asked
with Accept: application/json). Records are cached by symbol, so reruns don't
repeat requests; delete the cache file to refresh.
"""

import json
import time
from pathlib import Path

import requests

HGNC_FETCH = "https://rest.genenames.org/fetch/symbol/{}"
SYNONYM_FIELDS = ("alias_symbol", "prev_symbol", "alias_name", "prev_name")


class HgncClient:
    """Minimal HGNC client: one cached record per approved symbol."""

    def __init__(self, cache_path: Path, pause: float = 0.2):
        self.cache_path = Path(cache_path)
        self.pause = pause
        self.cache = (
            json.loads(self.cache_path.read_text()) if self.cache_path.exists() else {}
        )

    def save(self) -> None:
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        self.cache_path.write_text(json.dumps(self.cache))

    def record(self, symbol: str) -> dict | None:
        """The HGNC record for an approved symbol, or None if there isn't one."""
        if symbol not in self.cache:
            response = requests.get(HGNC_FETCH.format(symbol), timeout=60,
                                    headers={"Accept": "application/json"})
            response.raise_for_status()
            docs = response.json()["response"]["docs"]
            self.cache[symbol] = docs[0] if docs else None
            time.sleep(self.pause)
        return self.cache[symbol]

    def terms(self, symbol: str) -> list[tuple[str, str]]:
        """(term, kind) pairs: the symbol, its approved name, and its synonyms."""
        rec = self.record(symbol)
        if rec is None:
            return [(symbol, "approved_symbol")]
        out = [(rec["symbol"], "approved_symbol"), (rec["name"], "approved_name")]
        for field in SYNONYM_FIELDS:
            out += [(t, field) for t in rec.get(field, [])]
        return out
