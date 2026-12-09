"""Query the Open Targets Platform GraphQL API, with a JSON response cache.

Endpoint: https://api.platform.opentargets.org/api/v4/graphql. Responses are
cached by query and variables, so reruns don't repeat requests; delete the cache
file to refresh. Field names follow the schema as of December 2026, where a
disease's drugs are under `drugAndClinicalCandidates` (the older `knownDrugs`
field no longer exists).
"""

import hashlib
import json
import time
from pathlib import Path

import requests

OPENTARGETS_API = "https://api.platform.opentargets.org/api/v4/graphql"

SEARCH_DISEASES = """
query search($q: String!) {
  search(queryString: $q, entityNames: ["disease"], page: {index: 0, size: 10}) {
    hits { id name description }
  }
}"""

DISEASE_CHILDREN = """
query children($id: String!) {
  disease(efoId: $id) { id name children { id name } }
}"""

# One row per drug for this disease: its furthest stage, its targets (through
# its mechanisms of action) and the clinical reports behind it.
CLINICAL_CANDIDATES = """
query candidates($id: String!) {
  disease(efoId: $id) {
    id
    name
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug {
          id
          name
          drugType
          mechanismsOfAction {
            rows { actionType mechanismOfAction targets { id approvedSymbol } }
          }
        }
        clinicalReports {
          id
          source
          url
          title
          clinicalStage
          trialPhase
          trialOverallStatus
          trialStartDate
          trialWhyStopped
          trialStopReasonCategories
          drugs { drugFromSource drug { id name } }
        }
      }
    }
  }
}"""


class OpenTargetsClient:
    """Minimal GraphQL client for the Open Targets Platform."""

    def __init__(self, cache_path: Path, pause: float = 0.2):
        self.cache_path = Path(cache_path)
        self.pause = pause
        self.cache = (
            json.loads(self.cache_path.read_text()) if self.cache_path.exists() else {}
        )

    def query(self, query: str, variables: dict) -> dict:
        """The `data` of a query, from the cache if present. GraphQL errors raise."""
        key = hashlib.sha256(
            (query + json.dumps(variables, sort_keys=True)).encode()
        ).hexdigest()
        if key not in self.cache:
            response = requests.post(
                OPENTARGETS_API, json={"query": query, "variables": variables}, timeout=120
            )
            response.raise_for_status()
            body = response.json()
            if body.get("errors"):
                raise RuntimeError(f"Open Targets query failed: {body['errors']}")
            self.cache[key] = body["data"]
            time.sleep(self.pause)
        return self.cache[key]

    def save(self) -> None:
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        self.cache_path.write_text(json.dumps(self.cache))

    def search_diseases(self, text: str) -> list[dict]:
        return self.query(SEARCH_DISEASES, {"q": text})["search"]["hits"]

    def disease_tree(self, disease_id: str) -> list[dict]:
        """The disease and all its descendants, as {id, name, parent}."""
        out, queue, seen = [], [(disease_id, None)], set()
        while queue:
            did, parent = queue.pop(0)
            if did in seen:
                continue
            seen.add(did)
            d = self.query(DISEASE_CHILDREN, {"id": did})["disease"]
            if d is None:
                continue
            out.append({"id": d["id"], "name": d["name"], "parent": parent})
            queue += [(c["id"], d["id"]) for c in d["children"]]
        return out

    def clinical_candidates(self, disease_id: str) -> dict:
        """The disease's drugAndClinicalCandidates block ({count, rows})."""
        d = self.query(CLINICAL_CANDIDATES, {"id": disease_id})["disease"]
        return d["drugAndClinicalCandidates"] if d else {"count": 0, "rows": []}
