"""What the README says about the Nastran runs, read again from the .f06 files."""
import f06
import flutter
import numpy as np
import pytest

RUNS = ["f1_lowspeed_m015.f06", "f2_flutter_m030.f06", "f3_torsion_m040.f06", "f4_divergence_m055.f06",
        "f5_aero20x12_m030.f06", "f6_damping_g002_m030.f06", "f7_12modes_m030.f06", "flutter_gui.f06"]


@pytest.mark.parametrize("name", RUNS)
def test_g_and_frequency_mean_what_we_say(name):
    for root in f06.flutter(name).values():
        osc = root["f"] > 0.1
        p, v = root["p"][osc], root["V"][osc]
        assert np.allclose(root["g"][osc], 2 * p.real / p.imag, rtol=1e-4, atol=1e-7)
        assert np.allclose(root["f"][osc], p.imag / (2 * np.pi), rtol=1e-5)
        assert np.allclose(root["k"][osc], p.imag * 0.025 / v, atol=6e-5)


def test_modes_of_the_three_meshes():
    coarse, medium, fine = (f06.modes(f"m0_modal_{m}.f06")[:7] for m in ("coarse", "medium", "fine"))
    assert medium[:3] == pytest.approx([18.061, 112.139, 170.090], abs=1e-3)
    assert np.abs(medium / fine - 1).max() < 0.0025
    assert np.abs(coarse / fine - 1).max() > 0.015


def test_the_three_speeds_where_stability_changes():
    found = [(c["kind"], round(c["V"], 1), round(c["f"], 1)) for c in flutter.points()]
    assert found == [("flutter", 102.0, 121.7), ("stable again", 130.6, 112.6), ("flutter", 135.3, 76.7)]


def test_flutter_happens_at_the_mach_number_of_the_run():
    first = flutter.points()[0]
    assert first["V"] / 340.3 == pytest.approx(first["mach"], abs=1e-3)


@pytest.mark.parametrize("name, change", [("flutter_gui.f06", 0.0), ("f7_12modes_m030.f06", 0.0),
                                          ("f5_aero20x12_m030.f06", 0.4), ("f6_damping_g002_m030.f06", 2.6)])
def test_how_far_each_check_moves_the_flutter_speed(name, change):
    base = flutter.first_flutter("f2_flutter_m030.f06")["V"]
    assert 100 * (flutter.first_flutter(name)["V"] / base - 1) == pytest.approx(change, abs=0.05)


def test_there_is_no_divergence_at_190():
    """A real root passing through zero would leave one positive real root. Two appear, at once."""
    r = f06.flutter("f4_divergence_m055.f06")
    assert [round(c["V"], 1) for c in f06.crossings(r) if c["kind"] == "looks like divergence"] == [190.3]   # the misreading
    v = r[1]["V"]
    count = np.array([sum(r[n]["f"][i] == 0 and r[n]["p"][i].real > 0 for n in (1, 2)) for i in range(len(v))])
    assert count[v <= 190].max() == 0 and count[v >= 195].min() == 2
    assert r[2]["f"][v <= 190].min() > 15 and r[2]["g"][v <= 190].min() > 1      # already fluttering hard
    assert r[1]["p"].real[v <= 190].max() < -27                                   # the other root stays away


def test_static_load_carries_the_lift():
    disp, reaction = f06.static("wing_pload_v40_a2.f06.xz")
    assert len(disp) == 11625 and reaction[2] == pytest.approx(-2.3242, abs=1e-4)
    assert 1e3 * disp[11376][2] == pytest.approx(8.964, abs=1e-3)
