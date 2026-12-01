import json
import re

import pytest

from nvsim.dashboard import SCENARIOS, build_data, render


@pytest.fixture(scope="module")
def data():
    return build_data(runs=80, seed=7)


@pytest.fixture(scope="module")
def html(data):
    return render(data)


def test_page_makes_no_external_requests(html):
    # No URLs at all: no CDN, fonts, images, trackers or links (GDPR and zero third-party requests).
    low = html.lower()
    assert "http://" not in low and "https://" not in low and "//cdn" not in low
    assert not re.search(r"""(src|href)\s*=\s*["'](?!#)""", low)
    assert "@import" not in low and "fetch(" not in low and "xmlhttprequest" not in low


def test_page_is_clearly_labelled_as_simulated(html):
    assert "SIMULATED" in html and "no hardware" in html


def test_embedded_data_is_valid_json_and_complete(html, data):
    m = re.search(r'<script id="data" type="application/json">(.*?)</script>', html, re.S)
    parsed = json.loads(m.group(1))
    assert [s["id"] for s in parsed["scenarios"]] == [s[0] for s in SCENARIOS]
    n = parsed["meta"]["n"]
    for s in parsed["scenarios"]:
        assert len(s["s_cal"]) == len(s["alarm_cal"]) == len(s["truth"][0]) == n
    assert html.count("</script>") == 2          # the data block and the code block only


def test_headline_behaviours_appear_in_the_dashboard_metrics(data):
    k = data["metrics"]
    assert k["ok"]["p_alarm"] < 0.1                 # quiet when healthy
    assert k["offset3"]["p_alarm"] > 0.95           # large offset caught
    assert k["dropout"]["p_alarm"] > 0.95
    assert k["offset1"]["p_alarm"] < 0.5            # marginal fault mostly missed
    assert k["common"]["p_alarm"] < 0.15            # common-cause fault is a blind spot
    assert k["poor_cal"]["p_alarm"] > k["ok"]["p_alarm"]


def test_false_alarm_scenario_draws_a_run_that_really_has_a_false_alarm(data):
    # The picture must illustrate the point, and the page must say the run was chosen.
    s = next(x for x in data["scenarios"] if x["id"] == "poor_cal")
    assert sum(s["alarm_cal"]) > 0
    assert "chosen as the first one" in s["shown_note"]


def test_observed_false_alarm_rates_are_reported_next_to_the_nominal_one(data):
    m = data["meta"]
    assert m["nominal_fa_per_hour"] == pytest.approx(0.21, abs=0.02)
    assert m["observed_fa_per_hour_poor_cal"] > 5 * m["observed_fa_per_hour"]
