import pytest

from facts_grd.service import check_single_budget_term


def test_check_single_budget_term_passes_for_one_term():
    check_single_budget_term(["icesheets", "icesheets", "icesheets"])


def test_check_single_budget_term_raises_for_multiple_terms():
    with pytest.raises(
        ValueError, match=r"multiple budget terms \['glaciers', 'icesheets'\]"
    ):
        check_single_budget_term(["icesheets", "glaciers", "icesheets"])
