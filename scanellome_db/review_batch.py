"""One atomic, snapshot-bound batch of individual review decisions."""

import json
import re

from .acquisition import require
from .review_batch_verify import verify_batch
from .review_recheck import normalized_bundle, validate_request
from .review_validation import apply_selection, refresh_monitors


def validate_batch(request):
    common = {"action", "schema", "genus", "request_id", "expected_state_sha256", "actor", "origin", "run_id"}
    extra = request.keys() - common
    items = request.get("decisions")
    require(request.get("action") == "review_batch" and extra in ({"decisions"}, {"decisions", "confirm_representatives"})
            and isinstance(items, list) and 1 <= len(items) <= 100, "Choose 1 to 100 review decisions")
    keys = set()
    for item in items:
        require(isinstance(item, dict) and not (item.keys() & (common - {"action"})),
                "Invalid decision in review batch")
        if item.get("action") == "accept_review":
            validate_request(item)
        else:
            require(set(item) == {"review_id", "action", "species"} and item["action"] == "exclude"
                    and item["species"] == "" and isinstance(item["review_id"], str)
                    and re.fullmatch("[0-9a-f]{64}", item["review_id"]), "Invalid exclusion in review batch")
        require(item["review_id"] not in keys, "Choose each review only once")
        keys.add(item["review_id"])
    if "confirm_representatives" in extra:
        reps = request["confirm_representatives"]
        require(isinstance(reps, list) and 0 < len(reps) <= len(keys)
                and all(isinstance(a, str) and re.fullmatch("[A-Za-z0-9_.-]+", a) for a in reps)
                and reps == sorted(set(reps)), "Invalid representative confirmation")
    return extra


def select_batch(request, bundle, review):
    extra = validate_batch(request)
    require(request.get("actor") and request.get("request_id") and request.get("genus", review["genus"]) == review["genus"]
            and request.get("expected_state_sha256") == bundle["state_sha256"], "Reload Review before submitting the batch")
    reps = set(json.loads(bundle["files"]["tree_snapshot.json"])["representatives"])
    envelope = {k: v for k, v in request.items() if k not in extra and k != "action"}
    selected = [dict(envelope, **item) for item in request["decisions"]]
    accessions = [review["records"].get(item["review_id"], {}).get("accession") for item in selected]
    require(all(accessions) and len(set(accessions)) == len(selected), "Choose one decision per accession")
    require(request.get("confirm_representatives", []) == sorted(reps.intersection(accessions)),
            "Confirm all listed representatives before sending the batch")
    return selected


def replay_batch(repo, original, current, decision, before):
    bundle = normalized_bundle(original, before)
    review = json.loads(bundle["files"]["review.json"])
    entries = before.copy()
    choices = select_batch(decision, bundle, review)
    accepted, excluded = apply_selection(repo, bundle, review, entries, choices)
    review.setdefault("decisions", []).append(decision)
    refresh_monitors(review, current["files"], original["files"], decision)
    return review, entries, accepted, excluded
