import json
import shutil

import pytest

from probe_sequencing import resolution, sensitivity, tables


@pytest.mark.skipif(not shutil.which("vsearch"), reason="needs VSEARCH")
def test_merge_preserves_depth_and_recomputes_controls(tmp_path):
    src = tmp_path / "input"
    src.mkdir()
    c = "ACGT" * 25
    b = c[:50] + "A" + c[51:]
    other = "G" * 100
    design, counts = [], []
    for k in [0, 1]:
        for role in ["choice", "half1", "half2"]:
            run = f"{k}-{role}"
            design.append(
                dict(
                    dataset="test",
                    workflow="w",
                    run=run,
                    role=role,
                    configuration=json.dumps({"cut": ["w", k]}),
                    reason="test",
                )
            )
            for sample in ["s", "t"]:
                profile = {b: 7, c: 8} if not k else {c: 15}
                if role == "half1":
                    profile = {b: 3, c: 4} if not k else {c: 7}
                if role == "half2":
                    profile = {b: 4, c: 4} if not k else {c: 8}
                for f, n in profile.items():
                    counts.append(dict(run=run, sample=sample, feature=f, count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    dest = tmp_path / "report"
    sensitivity.sensitivity(dest, src)

    def shares(prefix):
        return next(
            r
            for r in tables.rows(dest / (prefix + "workflow_shares.tsv"))
            if r["outcome"] == "counts" and r["source"] == "cut"
        )

    assert float(shares("")["variance"]) > 0
    merged = shares("merged_")
    assert all(
        float(merged[k]) == 0 for k in ("variance", "mean_change", "split_variance")
    )
    result = list(tables.rows(dest / "merged_counts.tsv"))
    assert len(result) == 12 and {r["feature"] for r in result} == {c}
    assert {float(r["count"]) for r in result} == {7, 8, 15}
    (missing,) = tables.rows(dest / "merged_missing.tsv")
    assert missing["status"] == "merged into " + c and missing["feature"] == b
    assert len(list(tables.rows(dest / "merged_taxon_sources.tsv"))) == 2
    assert resolution.cluster({b: b, c: c, other: other}, {b: 10, c: 100}, 1) == {
        b: c,
        c: c,
        other: other,
    }


def test_report_outcome_and_example(tmp_path):
    import subprocess

    from probe_sequencing import example

    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome:
        pytest.skip("needs Chrome")
    folder = tmp_path / "demo"
    example.demo(folder)
    page = tmp_path / "check.html"
    page.write_text(
        (folder / "report.html").read_text()
        + """
    <script>
    const fixed=$("sources").textContent;
    const tests=[];
    for(const k of ["composition","counts","detection","richness","zeros"]){
      $("metric").value=k;
      $("metric").dispatchEvent(new Event("change"));
      tests.push($("lead").textContent.toLowerCase().includes(outcomes[k].toLowerCase()));
      tests.push($("sources").textContent===fixed);
      if(k==="composition")tests.push(!!document.querySelector("#overview .luck"));
      if(k==="zeros")tests.push($("luckNote").textContent.includes("probably too high"));
    }
    $("example").click();
    tests.push($("profile").textContent.includes("Mean relative abundance by workflow"));
    document.body.textContent=tests.every(Boolean)?"checks passed":JSON.stringify(tests);
    </script>"""
    )
    dom = subprocess.check_output(
        [
            chrome,
            "--headless",
            "--disable-gpu",
            "--disable-background-networking",
            f"--user-data-dir={tmp_path / 'profile'}",
            "--dump-dom",
            page.as_uri(),
        ],
        timeout=45,
    ).decode()
    assert "<body>checks passed" in dom, dom[-400:]
