"""
Tests for healer.web.interface — library listing, server limits and job payloads.
"""

import pytest

from healer.web.interface import list_building_blocks


class TestLibraryListing:
    def test_the_test_set_is_listed_last(self, data_config, test_bb_path):
        data_config(f'[lib]\npath = "{test_bb_path}"\n')
        keys = [entry["key"] for entry in list_building_blocks()]
        assert keys == ["lib", "test"]

    def test_entries_carry_a_label_and_size_but_no_path(self, monkeypatch):
        monkeypatch.delenv("HEALER_DATA_CONFIG", raising=False)
        (entry,) = list_building_blocks()
        assert set(entry) == {"key", "label", "count"}
        assert entry["label"] == "Test Set" and entry["count"] > 0

    def test_a_library_with_a_missing_file_is_left_out(self, data_config):
        data_config('[gone]\npath = "missing_processed.sdf"\n')
        assert [entry["key"] for entry in list_building_blocks()] == ["test"]


class TestServerLimits:
    @pytest.fixture
    def server_mode(self, monkeypatch):
        from healer.web import interface

        monkeypatch.setattr(interface, "SERVER_MODE", True)
        return interface

    def test_limits_are_returned_as_a_copy(self):
        from healer.web.interface import get_server_limits

        limits = get_server_limits()
        limits["max_total_products"] = -1
        assert get_server_limits()["max_total_products"] != -1

    def test_requests_pass_through_in_local_mode(self):
        from healer.web import interface

        params = {"max_total_products": None, "reaction_tags": ["all"]}
        assert interface.apply_server_limits(dict(params)) == params

    @pytest.mark.parametrize("requested", [10**9, None, 0])
    def test_unbounded_requests_are_capped(self, server_mode, requested):
        clamped = server_mode.apply_server_limits({"max_total_products": requested})
        assert (
            clamped["max_total_products"]
            == server_mode.SERVER_LIMITS["max_total_products"]
        )

    def test_values_below_the_cap_are_untouched(self, server_mode):
        clamped = server_mode.apply_server_limits({"max_total_products": 3})
        assert clamped["max_total_products"] == 3

    def test_a_limit_of_minus_one_is_not_enforced(self, server_mode, monkeypatch):
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "max_total_products", -1)
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "max_bbs_per_frag", -1)
        params = {"max_total_products": None, "max_bbs_per_frag": 500}
        assert server_mode.apply_server_limits(dict(params)) == params

    @pytest.mark.parametrize("requested, expected", [(0, 0), (5, 5), (50, 10)])
    def test_bbs_per_fragment_is_capped_only_above_the_limit(
        self, server_mode, monkeypatch, requested, expected
    ):
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "max_bbs_per_frag", 10)
        clamped = server_mode.apply_server_limits({"max_bbs_per_frag": requested})
        assert clamped["max_bbs_per_frag"] == expected

    def test_fragment_size_is_raised_to_the_minimum(self, server_mode, monkeypatch):
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "min_frag_size_min", 7)
        clamped = server_mode.apply_server_limits({"min_frag_size": 3})
        assert clamped["min_frag_size"] == 7

    def test_too_many_reaction_tags_are_rejected(self, server_mode, monkeypatch):
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "max_reaction_tags", 2)
        with pytest.raises(ValueError):
            server_mode.apply_server_limits({"reaction_tags": ["a", "b", "c"]})

    def test_the_all_tag_is_rejected_while_tags_are_limited(self, server_mode):
        with pytest.raises(ValueError):
            server_mode.apply_server_limits({"reaction_tags": ["All"]})

    def test_a_library_path_is_rejected(self, server_mode, test_bb_path):
        with pytest.raises(ValueError, match="Unknown building block library"):
            server_mode.apply_server_limits({"bb_source": test_bb_path})

    def test_a_library_key_is_accepted(self, server_mode):
        params = {"bb_source": "test"}
        assert server_mode.apply_server_limits(dict(params)) == params

    def test_the_all_tag_is_accepted_without_a_tag_limit(
        self, server_mode, monkeypatch
    ):
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "max_reaction_tags", -1)
        params = {"reaction_tags": ["all"]}
        assert server_mode.apply_server_limits(dict(params)) == params


class TestFragmentCounting:
    def test_a_single_component_counts_once(self):
        from healer.web.interface import count_molecular_fragments

        assert count_molecular_fragments("CCO") == 1

    def test_components_are_counted(self):
        from healer.web.interface import count_molecular_fragments

        assert count_molecular_fragments("c1ccccc1N.CC(=O)O") == 2

    def test_an_invalid_smiles_counts_as_zero(self):
        from healer.web.interface import count_molecular_fragments

        assert count_molecular_fragments("not-a-molecule") == 0


class TestResultFormatting:
    def test_display_rows_are_derived_from_the_records(self):
        from healer.web.interface import format_enumeration_results

        records = [
            {
                "ID": "HEAL_000000",
                "Product": "CCO",
                "BB1": "CC",
                "Similarity_to_query": 0.5,
            }
        ]
        display, original = format_enumeration_results(records, "molecule")

        assert len(display) == 1
        assert display[0]["Product"] == "CCO"
        assert display[0]["Similarity_to_query"] == 0.5
        assert original == records

    def test_no_records_gives_no_rows(self):
        from healer.web.interface import format_enumeration_results

        display, original = format_enumeration_results([], "molecule")
        assert display == [] and original == []

    def test_identifiers_and_urls_travel_with_their_block(self):
        from healer.web.interface import format_enumeration_results

        records = [
            {
                "Product": "CCO",
                "BB1": "CC",
                "BB2": "CO",
                "BBID1": "EN300-1",
                "URL1": "https://example.com/1",
                "BBID2": "",
                "URL2": "",
            }
        ]
        display, _ = format_enumeration_results(records, "molecule")

        assert display[0]["BBID1"] == "EN300-1"
        assert display[0]["URL1"] == "https://example.com/1"
        assert "BBID2" not in display[0] and "URL2" not in display[0]

    def test_site_mode_reports_the_added_block(self):
        from healer.web.interface import format_enumeration_results

        records = [
            {
                "Product": "CCO",
                "BB1": "CC",
                "BB2": "CO",
                "BBID2": "EN300-2",
                "URL2": "https://example.com/2",
            }
        ]
        display, _ = format_enumeration_results(records, "site")

        assert display[0]["BB"] == "CO"
        assert display[0]["BBID"] == "EN300-2"
        assert display[0]["URL"] == "https://example.com/2"


class TestEnumerationJob:
    """The wrapper both the Celery tasks and local mode run jobs through."""

    PARAMS = {
        "molecule": "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O",
        "bb_source": "test",
        "reaction_tags": ["all"],
        "sim_threshold": 0.0,
        "max_bbs_per_frag": 10,
        "retro_tree_depth": 1,
        "min_frag_size": 3,
        "n_compositions": 2,
        "max_total_products": 5,
    }

    @pytest.fixture(scope="class")
    def job(self):
        from healer.web.interface import run_enumeration_job

        seen = []
        payload = run_enumeration_job(
            "molecule", dict(self.PARAMS), on_stage=seen.append
        )
        return payload, seen

    def test_stages_are_reported_in_order(self, job):
        from healer.web.interface import STAGES

        _, seen = job
        assert seen == list(STAGES)

    def test_the_payload_carries_rows_and_stats(self, job):
        payload, _ = job
        assert payload["display"] and payload["complete"]
        assert set(payload["stats"]) == {"n_molecules", "seconds"}

    def test_the_query_row_is_not_counted(self, job):
        payload, _ = job
        assert payload["stats"]["n_molecules"] == len(payload["display"]) - 1

    def test_the_timing_excludes_the_library_load(self, job):
        payload, _ = job
        assert 0 <= payload["stats"]["seconds"] < 60

    def test_stages_are_optional(self):
        from healer.web.interface import run_enumeration_job

        payload = run_enumeration_job("molecule", dict(self.PARAMS))
        assert payload["stats"]["n_molecules"] >= 0

    @pytest.mark.parametrize("job_type", ["molecule", "site"])
    def test_jobs_use_the_configured_workers(self, monkeypatch, job_type):
        from healer.application.healer import _BaseHEALER
        from healer.web import interface

        enumerate_ = _BaseHEALER.enumerate
        seen = []

        def spy(self, *args, n_jobs=1, **kwargs):
            seen.append(n_jobs)
            return enumerate_(self, *args, **kwargs)

        monkeypatch.setattr(_BaseHEALER, "enumerate", spy)
        monkeypatch.setattr(interface, "WORKERS_PER_JOB", 3)
        params = (
            dict(self.PARAMS)
            if job_type == "molecule"
            else {
                "molecule": "c1ccccc1N",
                "bb_source": "test",
                "reaction_tags": ["all"],
                "max_total_products": 5,
            }
        )
        interface.run_enumeration_job(job_type, params)
        assert seen == [3]
