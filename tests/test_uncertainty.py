import math
import shutil
import subprocess
from pathlib import Path

import pytest

from probe_sequencing import aldex, example, tables, uncertainty


def obs(x):
    return [x, x - 0.1, x + 0.1, 0.09, 0, 0.25]


def test_worked_example_and_unequal_workflows():
    row, _ = uncertainty.combine(["A", "B", "C"], list(map(obs, [1.2, 0.9, 0.2])))
    assert row["var_preprocessing"] == pytest.approx(0.17555555555556)
    assert row["total_variance"] == pytest.approx(0.51555555555556)
    assert row["pct_preprocessing"] == pytest.approx(34, abs=0.1)
    assert row["range_excludes_zero"] == "yes"
    assert row["sample_multiplier"] == pytest.approx(0.09 / 0.17555555555556)
    row, _ = uncertainty.combine(["A", "B", "B"], list(map(obs, [1, 2, 4])))
    assert row["mean"] == 2
    assert row["var_workflows"] == 1 and row["var_settings"] == 0.5
    assert sum(row["var_" + k] for k in uncertainty.PARTS) == pytest.approx(
        row["total_variance"]
    )
    assert sum(row["pct_" + k] for k in uncertainty.PARTS) == pytest.approx(100)
    assert row["approximate_lower_95"] == pytest.approx(2 - 1.96 * math.sqrt(1.84))


def test_identical_missing_and_one_workflow():
    row, _ = uncertainty.combine(["A"] * 3, [obs(0.1)] * 3)
    assert row["var_preprocessing"] == 0 and row["sample_multiplier"] == ""
    assert row["range_excludes_zero"] == "no"
    row, _ = uncertainty.combine(["A", "A", "B"], [obs(1), obs(2), None])
    assert row["range_status"] == row["shares_status"] == "incomplete"
    assert row["pipelines_estimated"] == 2 and row["range_excludes_zero"] == ""
    assert row["var_workflows"] == 0 and row["var_settings"] == 0.25
    for missing in ([obs(1), None], [None, None]):
        row, _ = uncertainty.combine(["A", "B"], missing)
        assert row["pct_preprocessing"] == row["approximate_lower_95"] == ""
        assert row["range_status"] == "incomplete"


def test_wilson_and_abundance_without_groups(tmp_path):
    assert uncertainty.wilson(0, 10) == pytest.approx((0, 0.2775328))
    assert uncertainty.wilson(1, 10) == pytest.approx((0.7224672, 1))
    row, _ = uncertainty.combine(
        ["A", "A"],
        [(p, *uncertainty.wilson(p, 10), 0, p * (1 - p) / 10, 0) for p in [0, 0.4]],
        True,
    )
    assert row["mean"] == pytest.approx(0.2)
    assert row["var_read_sampling"] == pytest.approx(0.012)
    assert row["var_preprocessing"] == pytest.approx(0.04)
    assert row["range_low"] == 0 and "var_scale" not in row
    out = tmp_path / "report"
    example.demo(out)
    rows = list(tables.rows(out / "abundance_uncertainty.tsv"))
    assert len(rows) == 24 and all(r["pipelines_finished"] == "8" for r in rows)
    assert not (out / "effect_uncertainty.tsv").exists()


@pytest.mark.parametrize(
    "paired,stream,gamma",
    [(False, False, 0.5), (True, True, 0.5), (True, False, 0), (False, True, 0)],
)
def test_wrapper_identical_to_original(tmp_path, paired, stream, gamma):
    if not shutil.which("Rscript"):
        pytest.skip("needs R")
    try:
        aldex.runtime()
    except ImportError:
        pytest.skip("needs ALDEx3")
    path = Path(aldex.__file__).with_name("aldex_bridge.R")
    code = path.read_text()
    if stream:
        code = code.replace("streamsize = 256", "streamsize = 0.02")
    original = (
        code.split("i <- match(")[0]
        .replace("scale = capture_scale", "scale = ALDEx3::clr.sm")
        .replace(', "df"', "")
    )
    test = (
        original
        + "\nreference <- fit\n"
        + code
        + """
    stopifnot(identical(reference$estimate,fit$estimate),
              identical(reference$std.error,fit$std.error),
              identical(reference$p.val,fit$p.val), identical(reference$p.val.adj,fit$p.val.adj),
              identical(fit$streaming,EXPECTED), (length(chunks)>1)==EXPECTED,
              ncol(Lambda)==32, all(res$var_scale==as.numeric(args[3])^2),
              all(is.finite(res$lower_95)), all(res$lower_95<res$upper_95))
    if (as.numeric(args[3])==0) stopifnot(all(res$effect==res$mean_log2_effect))
    """.replace("EXPECTED", "TRUE" if stream else "FALSE")
    )
    (tmp_path / "check.R").write_text(test)
    tables.write_rows(
        tmp_path / "design.tsv",
        [dict(id=f"s{i}", condition=int(i < 4), subject=i % 4) for i in range(8)],
    )
    tables.write_rows(
        tmp_path / "matrix.tsv",
        [
            dict(id=f"f{j}", **{f"s{i}": (i + 2) * (j + 3) + i % 3 for i in range(8)})
            for j in range(6)
        ],
    )
    result = subprocess.run(
        [
            "Rscript",
            "--vanilla",
            "check.R",
            "42",
            "32",
            str(gamma),
            "paired" if paired else "independent",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


def test_uncertainty_controls(tmp_path, monkeypatch):
    from probe_sequencing import sensitivity

    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome or not shutil.which("vsearch"):
        pytest.skip("needs Chrome and VSEARCH")
    a = "ACGT" * 25
    b = a[:50] + "A" + a[51:]
    c = "TGCA" * 25
    d = "GATC" * 25
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    plans = [("one", "DADA2", 1), ("two", "OTU", 1), ("three", "OTU", 2)]
    tables.write_rows(
        inputs / "design.tsv",
        [
            dict(
                dataset="study",
                workflow=w,
                run=r,
                role="choice",
                reason="fixture",
                baseline=int(i == 1),
                configuration='{"cut":["length",%d]}' % i,
            )
            for r, w, i in plans
        ],
    )
    tables.write_rows(
        inputs / "counts.tsv",
        [
            dict(run=r, sample=s, feature=f, count=n)
            for j, (r, w, i) in enumerate(plans)
            for s in "abcdef"
            for f, n in [
                (a, 100 + j),
                (b, 1 if not j else 0),
                (c, 40 + j),
                (d, 15 if j else 0),
            ]
        ],
    )
    tables.write_rows(
        inputs / "groups.tsv",
        [dict(dataset="study", sample=s, group=g) for s, g in zip("abcdef", "aaabbb")],
    )
    monkeypatch.setattr(aldex, "runtime", lambda: "fixture")

    def fit(features, names, values, *args):
        shift = values[features.index(c)][0] - 40
        out = []
        for f in features:
            val = 1 if f == a else shift * 0.4
            out.append(
                dict(
                    feature=f,
                    effect=val,
                    mean_log2_effect=val,
                    mean_hc3_se=0.2,
                    mc_effect_sd=0.2,
                    lower_95=val - 0.65,
                    upper_95=val + 0.65,
                    var_counts=0.02,
                    var_samples=0.02,
                    var_scale=0.25,
                    p=0.2,
                    p_adj_bh=0.2,
                )
            )
        return out, {}, []

    monkeypatch.setattr(aldex, "compare", fit)
    report = tmp_path / "report"
    sensitivity.sensitivity(report, inputs, case="a", control="b")
    html = (report / "report.html").read_text(encoding="utf8")
    test = tmp_path / "instrument.html"
    test.write_text(
        html
        + """
<script>
try {
const assertU=(ok,name)=>{if(!ok)throw Error(name)};
const chooseU=(id,v)=>{$(id).value=v;$(id).dispatchEvent(new Event("change"))};
const nextU=()=>$("uNext").click();
assertU($("uResolution").value==="merged" && $("uMode").value==="effect","defaults");
assertU($("uFeature").selectedOptions[0].text.startsWith("TGCA"),"initial mixed feature");
assertU($("uText").textContent.includes("DADA2")&&$("uBack").disabled,"standard");
nextU();
assertU($("uPlot").querySelectorAll("svg").length===3,"forest");
nextU();assertU($("uText").textContent.includes("unknown"),"unknown truth");
nextU();assertU($("uText").textContent.includes("at least 95%"),"envelope");
nextU();assertU($("uPlot").querySelectorAll(".uStack span").length===5,"components");
nextU();
const beforeU=$("uPlot").textContent;
$("uMultiplier").value=20;$("uMultiplier").dispatchEvent(new Event("input"));
assertU($("uNext").disabled&&beforeU!==$("uPlot").textContent&&$("uText").textContent.includes("20×"),"projection");
$("uBack").click();
chooseU("uResolution","exact");
$("uSearch").value="GATC";$("uSearch").dispatchEvent(new Event("input"));
nextU();assertU($("uPlot").textContent.includes("not detected"),"missing");
nextU();nextU();assertU($("uText").textContent.includes("Incomplete"),"incomplete");
$("uTable").querySelectorAll("th button")[1].click();
assertU($("uTable").querySelectorAll("tbody tr").length===4,"sort");
chooseU("uMode","abundance");chooseU("uSample","f");
assertU($("uPlot").textContent.includes("Estimated relative abundance"),"abundance");
for(let i=0;i<5;i++)nextU();
assertU($("uScaleLabel").textContent==="Sampling depth","depth");
document.body.textContent="uncertainty passed";
}catch(e){document.body.textContent="failed "+e.message}
</script>""",
        encoding="utf8",
    )
    dom = subprocess.check_output(
        [
            chrome,
            "--headless",
            "--disable-gpu",
            "--disable-background-networking",
            f"--user-data-dir={tmp_path / 'profile'}",
            "--dump-dom",
            test.as_uri(),
        ],
        timeout=45,
    ).decode()
    assert ">uncertainty passed</body>" in dom, dom[-450:]
