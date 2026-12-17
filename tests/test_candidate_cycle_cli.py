import pytest

from scanellome_db.cli import main, parser


def test_candidate_update_reuses_snapshot_and_passes_target(repo, tmp_path, monkeypatch, capsys):
    calls = []

    def cycle(repository, genera, output, **options):
        calls.append((repository, genera, output, options))
        return {"status": "ready", "exports": []}

    monkeypatch.setattr("scanellome_db.candidate_cycle.candidate_cycle", cycle)
    source = tmp_path / "download"
    output = tmp_path / "run"
    assert main([
        "candidate-update", "alpha", "beta", "--repo", str(repo.root),
        "--input", str(source), "--out", str(output), "--version", "2026.1",
        "--threads", "10", "--email", "curator@example.org",
    ]) == 0
    assert calls == [(repo, ["alpha", "beta"], output, {
        "version": "2026.1", "threads": 10, "email": "curator@example.org",
        "input": source, "refresh_only": False,
    })]
    assert "Candidate run: ready" in capsys.readouterr().out


def test_candidate_refresh_does_not_require_download_options(repo, tmp_path, monkeypatch):
    options = []

    def cycle(_repo, _genera, _output, **kwargs):
        options.append(kwargs)
        return {"status": "incomplete", "exports": [{"genus": "Hetorquevirus"}]}

    monkeypatch.setattr("scanellome_db.candidate_cycle.candidate_cycle", cycle)
    assert main([
        "candidate-refresh", "small", "--repo", str(repo.root),
        "--out", str(tmp_path / "refresh"),
    ]) == 0
    assert options == [{
        "version": None, "threads": 4, "email": "", "input": None,
        "refresh_only": True,
    }]


def test_candidate_busy_run_reports_skip(repo, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(
        "scanellome_db.candidate_cycle.candidate_cycle",
        lambda *_args, **_kwargs: {"status": "skipped", "reason": "busy"},
    )
    assert main([
        "candidate-update", "alpha", "--repo", str(repo.root),
        "--out", str(tmp_path / "run"),
    ]) == 0
    assert "busy" in capsys.readouterr().out


def test_candidate_application_error_is_a_failed_command(repo, tmp_path, monkeypatch, capsys):
    def fail(*_args, **_kwargs):
        raise ValueError("Pending application journal requires recovery")

    monkeypatch.setattr("scanellome_db.candidate_cycle.candidate_cycle", fail)
    assert main([
        "candidate-update", "alpha", "--repo", str(repo.root),
        "--out", str(tmp_path / "run"),
    ]) == 1
    assert "Pending application journal" in capsys.readouterr().err


def test_candidate_refresh_rejects_input_snapshot():
    with pytest.raises(SystemExit):
        parser().parse_args(["candidate-refresh", "alpha", "--out", "run", "--input", "download"])
