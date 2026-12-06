"""
API route tests using FastAPI's TestClient (no server, no Redis/Celery needed).

All tests run in LOCAL mode: HEALER_SERVER_MODE is not set / set to 'false',
so jobs run synchronously and results are available immediately after the POST.
"""

import os

import pytest

# Force local mode before any healer imports so the routes module sees the
# correct value at import time.
os.environ.setdefault("HEALER_SERVER_MODE", "false")

from fastapi.testclient import TestClient

from healer.web.app import app
from tests.conftest import ASPIRIN_SMILES


@pytest.fixture(scope="module")
def client() -> TestClient:
    with TestClient(app) as c:
        yield c


def test_health_check(client: TestClient):
    resp = client.get("/api/health")
    assert resp.status_code == 200
    body = resp.json()
    assert body["status"] == "ok"


def test_get_building_blocks(client: TestClient):
    resp = client.get("/api/info/building-blocks")
    assert resp.status_code == 200
    libraries = resp.json()["building_blocks"]
    assert libraries[-1]["key"] == "test"
    assert all(set(entry) == {"key", "label", "count"} for entry in libraries)


def test_get_limits(client: TestClient):
    resp = client.get("/api/info/limits")
    assert resp.status_code == 200
    body = resp.json()
    assert "limits" in body
    assert "server_mode" in body


def test_get_mode(client: TestClient):
    resp = client.get("/api/info/mode")
    assert resp.status_code == 200
    assert "mode" in resp.json()


def test_molecule_enumeration_submit_and_poll(client: TestClient):
    """
    POST a valid molecule and confirm we get a completed job with results.

    Key choices:
    - bb_source='test': uses the bundled 100-BB SDF, always available.
    - reaction_tags=['all']: maximize chance of reactions firing.
    - sim_threshold=0.0: accept all BBs regardless of similarity.
    - max_total_products=5: fast, we just need to confirm the pipeline works.
    - retro_tree_depth=1: single split, fastest path.
    - min_frag_size=3: allow small fragments reachable by the test BB library.
    """
    payload = {
        "molecule": "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O",  # penicillin
        "bb_source": "test",
        "reaction_tags": ["all"],
        "sim_threshold": 0.0,
        "max_bbs_per_frag": 10,
        "retro_tree_depth": 1,
        "min_frag_size": 3,
        "n_compositions": 5,
        "max_total_products": 5,
    }
    submit_resp = client.post("/api/enumerate/molecule", json=payload)
    assert submit_resp.status_code == 200, submit_resp.text
    submit_body = submit_resp.json()
    assert "job_id" in submit_body
    job_id = submit_body["job_id"]

    # In local mode the job is synchronous — poll immediately
    poll_resp = client.get(f"/api/jobs/{job_id}")
    assert poll_resp.status_code == 200, poll_resp.text
    poll_body = poll_resp.json()

    assert poll_body["status"] == "SUCCESS", (
        f"Job ended with status {poll_body['status']}. Check server logs for errors."
    )
    assert poll_body["result"] is not None
    assert "display" in poll_body["result"]
    assert "complete" in poll_body["result"]
    # At minimum the query molecule itself is always returned
    assert len(poll_body["result"]["complete"]) >= 1

    stats = poll_body["result"]["stats"]
    assert stats["n_molecules"] == len(poll_body["result"]["display"]) - 1
    assert stats["seconds"] >= 0
    # Local mode runs inside the request, so no stage is ever reported
    assert poll_body["progress"] is None


def test_molecule_enumeration_invalid_smiles(client: TestClient):
    """
    Submitting an invalid SMILES string should result in a FAILURE job status,
    not a server crash.
    """
    payload = {
        "molecule": "THIS_IS_NOT_A_SMILES",
        "bb_source": "test",
        "reaction_tags": ["amide coupling"],
        "sim_threshold": 0.0,
        "max_total_products": 1,
    }
    submit_resp = client.post("/api/enumerate/molecule", json=payload)
    assert submit_resp.status_code == 200, submit_resp.text
    job_id = submit_resp.json()["job_id"]

    poll_resp = client.get(f"/api/jobs/{job_id}")
    assert poll_resp.status_code == 200
    assert poll_resp.json()["status"] == "FAILURE"


def test_job_not_found(client: TestClient):
    """Polling a non-existent job ID returns 404."""
    resp = client.get("/api/jobs/00000000-0000-0000-0000-000000000000")
    assert resp.status_code == 404


def test_site_enumeration_submit_and_poll(client: TestClient):
    """
    POST a valid site enumeration request and confirm successful completion.
    Very permissive rules so the 100-BB test library passes the property filter.
    """
    payload = {
        "molecule": "CC(=O)Oc1ccccc1C(=O)O",  # aspirin
        "bb_source": "test",
        "reaction_tags": ["all"],
        "rules": {
            "MW": [0, 1000],
            "HBD": [0, 10],
            "HBA": [0, 20],
            "TPSA": [0, 500],
            "RotB": [0, 20],
            "Rings": [0, 20],
            "ArRings": [0, 10],
            "Chiral": [0, 10],
        },
        "max_total_products": 5,
    }
    submit_resp = client.post("/api/enumerate/site", json=payload)
    assert submit_resp.status_code == 200, submit_resp.text
    job_id = submit_resp.json()["job_id"]

    poll_resp = client.get(f"/api/jobs/{job_id}")
    assert poll_resp.status_code == 200
    body = poll_resp.json()
    assert body["status"] == "SUCCESS", f"Job failed: {body}"
    assert len(body["result"]["complete"]) >= 1


def test_cancel_nonexistent_job_local_mode(client: TestClient):
    """In local mode, canceling a nonexistent job returns 400."""
    resp = client.post("/api/jobs/nonexistent-job-id/cancel")
    assert resp.status_code == 400


def test_canceling_a_known_job_reports_canceled(client: TestClient):
    """The cancel endpoint and the job store agree on the spelling."""
    submit = client.post(
        "/api/enumerate/molecule",
        json={"molecule": "CCO", "bb_source": "test", "max_total_products": 1},
    )
    job_id = submit.json()["job_id"]

    resp = client.post(f"/api/jobs/{job_id}/cancel")
    assert resp.status_code == 200
    assert resp.json()["status"] == "canceled"
    assert client.get(f"/api/jobs/{job_id}").json()["status"] == "CANCELED"


class TestUtilityEndpoints:
    def test_reaction_tags_are_listed(self, client: TestClient):
        response = client.get("/api/utils/reaction-tags")
        assert response.status_code == 200
        tags = response.json()
        assert isinstance(tags, list) and "amide coupling" in tags

    def test_smiles_becomes_a_molfile(self, client: TestClient):
        response = client.post("/api/utils/smiles-to-mol", json={"smiles": "CCO"})
        assert response.status_code == 200
        assert response.json()["molblock"].endswith("M  END\n")

    def test_an_invalid_smiles_is_rejected(self, client: TestClient):
        response = client.post(
            "/api/utils/smiles-to-mol", json={"smiles": "not-a-molecule"}
        )
        assert response.status_code in (400, 500)

    def test_a_molecule_renders_with_indices(self, client: TestClient):
        response = client.post(
            "/api/utils/render-mol-with-indices", json={"smiles": "c1ccccc1N"}
        )
        assert response.status_code == 200
        assert response.json()["svg"].startswith("data:image/svg+xml;base64,")

    def test_a_result_renders_with_highlighted_blocks(self, client: TestClient):
        response = client.post(
            "/api/utils/render-result",
            json={"smiles": "CC(=O)NCc1ccccc1", "bbs": ["CC(=O)O", "NCc1ccccc1"]},
        )
        assert response.status_code == 200
        assert response.json()["svg"].startswith("data:image/svg+xml;base64,")

    def test_a_result_renders_without_blocks(self, client: TestClient):
        response = client.post(
            "/api/utils/render-result", json={"smiles": "CC(=O)NCc1ccccc1"}
        )
        assert response.status_code == 200

    def test_rendering_falls_back_when_blocks_do_not_match(self, client: TestClient):
        """A non-matching block must still produce the plain molecule."""
        response = client.post(
            "/api/utils/render-result", json={"smiles": "CCO", "bbs": ["c1ccncc1"]}
        )
        assert response.status_code == 200
        assert response.json()["svg"]


class TestDownload:
    def test_a_finished_job_can_be_downloaded(self, client: TestClient):
        submit = client.post(
            "/api/enumerate/molecule",
            json={
                "molecule": ASPIRIN_SMILES,
                "bb_source": "test",
                "max_total_products": 3,
            },
        )
        job_id = submit.json()["job_id"]

        response = client.get(f"/api/jobs/{job_id}/download")
        assert response.status_code == 200
        assert response.headers["content-type"].startswith("text/csv")
        assert "ID,Product" in response.text

    def test_downloading_an_unknown_job_is_rejected(self, client: TestClient):
        assert client.get("/api/jobs/does-not-exist/download").status_code == 404


class TestServerMode:
    @pytest.fixture
    def server_mode(self, monkeypatch):
        from healer.web import interface, routes

        monkeypatch.setattr(interface, "SERVER_MODE", True)
        monkeypatch.setattr(routes, "SERVER_MODE", True)
        return interface

    def test_the_all_tag_is_rejected(self, client: TestClient, server_mode):
        response = client.post(
            "/api/enumerate/molecule",
            json={"molecule": "CCO", "reaction_tags": ["all"]},
        )
        assert response.status_code == 400
        assert "all" in response.json()["detail"]

    def test_too_many_tags_are_rejected(
        self, client: TestClient, server_mode, monkeypatch
    ):
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "max_reaction_tags", 1)
        response = client.post(
            "/api/enumerate/site",
            json={"molecule": "CCO", "reaction_tags": ["amide", "azole"]},
        )
        assert response.status_code == 400

    def test_the_all_tag_is_hidden_while_tags_are_limited(
        self, client: TestClient, server_mode
    ):
        assert "all" not in client.get("/api/utils/reaction-tags").json()

    def test_the_all_tag_is_listed_without_a_tag_limit(
        self, client: TestClient, server_mode, monkeypatch
    ):
        monkeypatch.setitem(server_mode.SERVER_LIMITS, "max_reaction_tags", -1)
        assert "all" in client.get("/api/utils/reaction-tags").json()

    def test_a_library_path_is_rejected(
        self, client: TestClient, server_mode, test_bb_path
    ):
        response = client.post(
            "/api/enumerate/molecule",
            json={"molecule": "CCO", "bb_source": test_bb_path},
        )
        assert response.status_code == 400
