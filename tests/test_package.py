import json
from collections import Counter
from pathlib import Path

import pytest

from probe_sequencing import cli, pipelines, reports, workbench


def test_module_entrypoint(monkeypatch, capsys):
    import runpy
    import sys

    monkeypatch.setattr(sys, "argv", ["probe", "--version"])
    with pytest.raises(SystemExit) as exc:
        runpy.run_module("probe_sequencing", run_name="__main__")
    assert exc.value.code == 0
    assert capsys.readouterr().out.strip() == f"probe {cli.__version__}"


def test_demo_and_replay(tmp_path, capsys, monkeypatch):
    first, second = tmp_path / "first", tmp_path / "second"
    assert cli.main(["--json", "demo", "-o", str(first)]) == 0
    data = json.loads(capsys.readouterr().out)["result"]["summary"]
    assert (data["mode"], data["runs"], data["pipelines"]) == ("Synthetic", 24, 8)
    assert "PROBE" in (first / "report.html").read_text(encoding="utf8")
    assert reports.verify(first)["verified"] >= 10
    calls = Counter()
    original = reports.reads.fingerprint

    def track(path):
        if Path(path).parent == first:
            calls[Path(path).name] += 1
        return original(path)

    monkeypatch.setattr(reports.reads, "fingerprint", track)
    pipelines.replay(first, second)
    assert calls["counts.tsv"] == max(calls.values()) == 1
    assert (first / "workflow_shares.tsv").read_bytes() == (
        second / "workflow_shares.tsv"
    ).read_bytes()
    with pytest.raises(FileExistsError):
        pipelines.replay(first, second)


def test_schema_and_zero_matched_runs(capsys):
    assert cli.main(["schema"]) == 0
    tools = {t["name"]: t for t in json.loads(capsys.readouterr().out)["tools"]}
    assert {
        "sensitivity",
        "demo",
        "benchmark",
        "design",
        "verify",
        "replay",
        "summarize",
        "swaps",
        "merge-order",
    } == set(tools)
    assert tools["merge-order"]["external"] and tools["merge-order"]["writes"]
    assert tools["swaps"]["external"] and tools["swaps"]["writes"]
    assert not any(t["network"] for t in tools.values())
    assert (
        tools["sensitivity"]["inputSchema"]["properties"]["matched_runs"]["minimum"]
        == 0
    )


def test_browser_workspace(tmp_path):
    with pytest.raises(ValueError):
        workbench.prepare(
            tmp_path, dict(command="demo", arguments=dict(output="../outside"))
        )
    args = workbench.prepare(
        tmp_path, dict(command="demo", arguments=dict(output="inside"))
    )
    assert args.output == Path(tmp_path / "inside")
    with pytest.raises(ValueError):
        workbench.prepare(
            tmp_path, dict(command="design", arguments=dict(output="plan"))
        )


def test_plan_and_command_help(tmp_path, capsys):
    for cmd in ("demo", "design", "sensitivity", "benchmark", "workbench"):
        with pytest.raises(SystemExit) as exc:
            cli.main([cmd, "--help"])
        assert exc.value.code == 0
        assert "usage: probe" in capsys.readouterr().out
    plan = tmp_path / "plan"
    assert cli.main(["design", "--assay", "bulk", "-o", str(plan)]) == 0
    assert "PROBE" in (plan / "report.html").read_text(encoding="utf8")
    assert reports.verify(plan)["verified"] > 0


def test_lock_must_be_in_manifest(tmp_path):
    root = tmp_path / "demo"
    cli.main(["demo", "-o", str(root)])
    path = root / "checksums.json"
    hashes = json.loads(path.read_text(encoding="utf-8"))
    # Older reports can cover some tables only through the lock.
    del hashes["counts.tsv"]
    path.write_text(json.dumps(hashes), encoding="utf-8")
    assert reports.verify(root)["verified"] == len(hashes) + 1
    del hashes["run.lock.json"]
    path.write_text(json.dumps(hashes), encoding="utf-8")
    with pytest.raises(ValueError, match="run.lock.json"):
        reports.verify(root)
    with pytest.raises(ValueError, match="run.lock.json"):
        pipelines.replay(root, tmp_path / "repeat")
    assert not (tmp_path / "repeat").exists()
