"""The documentation: links that lead somewhere, pictures that exist, and numbers that match results/."""
import csv
import re

import pytest
from conftest import ROOT

PAGES = sorted(p for p in ROOT.rglob("*.md") if ".git" not in p.parts and ".pytest_cache" not in p.parts)


def anchors(page):
    """The names GitHub gives to the headings of a page."""
    heads = re.findall(r"^#+ (.+)$", page.read_text(), re.M)
    plain = [re.sub(r"\[([^]]*)\]\([^)]*\)", r"\1", h).replace("`", "").replace("*", "").strip().lower() for h in heads]
    return {re.sub(r"[^\w\- ]", "", h).replace(" ", "-") for h in plain}


def table(name):
    with open(ROOT / "results" / name) as fh:
        return list(csv.DictReader(fh))


@pytest.mark.parametrize("page", PAGES, ids=lambda p: str(p.relative_to(ROOT)))
def test_links_and_pictures(page):
    text = page.read_text()
    targets = re.findall(r"\]\(([^)\s]+)\)", text) + re.findall(r'src="([^"]+)"', text)
    for target in targets:
        if target.startswith("http"):
            continue
        name, _, anchor = target.partition("#")
        file = (page.parent / name).resolve() if name else page
        assert file.exists(), f"{target} does not exist"
        if anchor:
            assert anchor in anchors(file), f"{target}: no such heading"


def test_every_figure_is_shown_somewhere():
    everything = "".join(p.read_text() for p in PAGES)
    for figure in (ROOT / "figures").rglob("*.*"):
        assert figure.name in everything, f"{figure.name} is not used"


def test_numbers_in_the_readme():
    text = re.sub(r"\s+", " ", (ROOT / "README.md").read_text())
    found = [r for r in table("flutter_points.csv") if r["run"] == "matched-Mach runs"]
    check = [r for r in table("check_flutter.csv") if r["method"] == "independent solver, its own modes"]
    for ours, theirs in zip(found, check, strict=True):
        v, f = float(ours["V_mps"]), float(ours["f_Hz"])
        assert f"{v:.1f} m/s" in text and f"{f:.1f} Hz" in text
        assert f"{v:.2f} m/s, {f:.2f} Hz" in text
        assert f"{float(theirs['V_mps']):.2f} m/s, {float(theirs['f_Hz']):.2f} Hz" in text
    textbook = next(r for r in table("check_flutter.csv") if r["method"] == "strip theory, first bending and torsion only")
    assert f"{float(textbook['V_mps']):.0f} m/s" in text
    kicks = table("kick.csv")
    worst_f = max(abs(float(r["f_kick_Hz"]) / float(r["f_SOL145_Hz"]) - 1) for r in kicks)
    worst_z = max(abs(float(r["zeta_kick_pct"]) - float(r["zeta_SOL145_pct"])) for r in kicks)
    assert worst_f < 0.006 and "within 0.6 % in frequency" in text and f"{worst_z:.2f} percentage points" in text
    scores = {(r["part"], r["model"], r["quantity"]): float(r["value"]) for r in table("network.csv")}
    for model in ("network", "reduced order"):
        row = [scores["steady", model, q] for q in ("weights", "Cp rms error", "normal force rms error")]
        assert f"| {row[0]:,.0f} | {row[1]:.4f} | {row[2]:.4f} |" in text
    load = {r["quantity"]: r for r in table("static_load.csv")}
    assert f"{float(load['lift, N']['Nastran']):.3f} N, against {float(load['lift, N']['check']):.3f} N" in text
    speeds = {r["wing"]: r["divergence_mps"] for r in table("divergence.csv")}
    assert speeds["doublet lattice, the wing as it is, Mach 0 to 0.7"] == "none"
    assert f"{float(speeds['doublet lattice, sections kept straight']):.0f} m/s" in text
    arch = next(float(r["chordwise_over_spanwise_curvature"]) for r in table("arching.csv") if float(r["y_mm"]) == 100)
    assert f"{-arch:.3f} times" in text
    tip = load["tip deflection, mm"]
    assert f"{float(tip['Nastran']):.2f} mm" in text and f"{float(tip['check']):.2f} mm" in text


def test_number_of_checks_is_the_number_we_claim(request):
    claimed = {int(n) for n in re.findall(r"(\d+) checks", (ROOT / "README.md").read_text())}
    if len({item.path for item in request.session.items}) < 6:
        pytest.skip("only counted when the whole suite runs")
    assert claimed == {len(request.session.items)}
