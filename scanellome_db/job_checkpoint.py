"""Pass an immutable update between separate GitHub runners."""

import json
import re

from .acquisition import require
from .config import save_json
from .core import digest


def _files(root):
    files = {}
    for path in sorted(root.rglob("*")):
        require(not path.is_symlink(), "Unexpected link in checkpoint")
        if path.is_dir() or path == root / "checkpoint.json":
            continue
        name = path.relative_to(root)
        require(path.is_file() and not any(p.startswith(".") for p in name.parts),
                "Unsupported checkpoint entry")
        files[name.as_posix()] = digest(path)
    return files


def _identity(env, base, stage, selected, version, threads):
    require(env["GITHUB_RUN_ID"].isdecimal() and int(env["GITHUB_RUN_ID"]) > 0
            and int(env["GITHUB_RUN_ATTEMPT"]) > 0 and re.fullmatch("[0-9a-f]{40}", base)
            and re.fullmatch("[0-9a-f]{40}", env["GITHUB_SHA"]), "Invalid workflow identity")
    return dict(schema="scanellome-job-v1", stage=stage, run_id=env["GITHUB_RUN_ID"],
                origin=env["GITHUB_SHA"], base=base, genera=selected, version=version, threads=threads)


def save(root, env, base, stage, selected, version, threads):
    path = root / "checkpoint.json"
    info = _identity(env, base, stage, selected, version, threads)
    info.update(attempt=int(env["GITHUB_RUN_ATTEMPT"]), files=_files(root))
    save_json(path, info)
    return digest(path)


def restore(root, env, base, stage, selected, version, threads):
    path = root / "checkpoint.json"
    require(root.is_dir() and not root.is_symlink() and path.is_file() and not path.is_symlink()
            and digest(path) == env.get("CHECKPOINT_SHA256"), "Missing or changed checkpoint manifest")
    info = json.loads(path.read_bytes())
    expected = _identity(env, base, stage, selected, version, threads)
    require(all(info.get(k) == v for k, v in expected.items()) and
            0 < info["attempt"] <= int(env["GITHUB_RUN_ATTEMPT"]),
            "Checkpoint belongs to a different request or revision")
    require(_files(root) == info["files"], "Checkpoint files are incomplete or have changed")
    plan = json.loads((root / "cycle-plan.json").read_bytes())
    require(plan["status"] == stage and plan["base_commit"] == base, "Invalid cycle checkpoint")
    path.unlink()
    print(f"Resuming from {stage} (run {info['run_id']}, attempt {info['attempt']})", flush=True)
