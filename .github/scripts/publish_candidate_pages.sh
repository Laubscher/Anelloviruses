#!/usr/bin/env bash
set -euo pipefail

extras=$1
shift

# Only the publisher changes between attempts. Verified trees stay in RUNNER_TEMP.
for attempt in 1 2 3; do
    revision=$(git rev-parse HEAD)
    echo "Candidate publisher $revision (attempt $attempt), workflow $GITHUB_SHA"
    venv=$(mktemp -d "$RUNNER_TEMP/publisher.XXXXXXXX")
    env -u GH_TOKEN python3 -m venv "$venv"
    env -u GH_TOKEN "$venv/bin/python" -m pip install ".[$extras]"
    status=0
    SCANELLOME_PUBLISHER_SHA="$revision" "$venv/bin/python" -m "$@" || status=$?
    if (( status != 75 )); then
        exit "$status"
    fi

    # The publisher fetched this trusted ref before returning 75.
    next=$(git rev-parse refs/remotes/origin/dev)
    if [[ "$next" == "$revision" || "$attempt" == 3 ]]; then
        echo "::error::No stable dev revision. Re-run the failed publication job."
        exit 75
    fi
    git checkout --detach "$next"
done
