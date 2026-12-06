"""Tests for the Celery task definitions."""

import pytest

celery = pytest.importorskip("celery", reason="celery is an optional dependency")

from healer.web import celery_worker  # noqa: E402


class TestConfiguration:
    def test_the_app_is_named_and_wired_to_a_broker(self):
        assert celery_worker.celery_app.main == "healer_worker"
        assert celery_worker.celery_app.conf.broker_url

    def test_json_serialization_is_enforced(self):
        conf = celery_worker.celery_app.conf
        assert conf.task_serializer == "json"
        assert conf.result_serializer == "json"
        assert conf.accept_content == ["json"]

    def test_results_expire_so_redis_does_not_grow_without_bound(self):
        assert celery_worker.celery_app.conf.result_expires > 0

    def test_the_broker_url_follows_the_environment(self, monkeypatch):
        import importlib

        monkeypatch.setenv("HEALER_REDIS_URL", "redis://example.test:6379/1")
        reloaded = importlib.reload(celery_worker)
        assert reloaded.REDIS_URL == "redis://example.test:6379/1"

        monkeypatch.delenv("HEALER_REDIS_URL")
        importlib.reload(celery_worker)


class TestTaskRegistration:
    @pytest.mark.parametrize(
        "name",
        [
            "healer.web.celery_worker.task_enumerate_molecule",
            "healer.web.celery_worker.task_enumerate_site",
        ],
    )
    def test_tasks_are_registered_under_their_documented_names(self, name):
        assert name in celery_worker.celery_app.tasks

    def test_callers_pass_only_the_request_payload(self):
        """bind=True absorbs `self`, so callers supply just the params dict."""
        import inspect

        task = celery_worker.celery_app.tasks[
            "healer.web.celery_worker.task_enumerate_molecule"
        ]
        assert list(inspect.signature(task.run).parameters) == ["params"]


class TestStageReporting:
    def test_each_stage_is_published_as_task_state(self):
        class FakeTask:
            def __init__(self):
                self.states = []

            def update_state(self, state, meta):
                self.states.append((state, meta))

        task = FakeTask()
        report = celery_worker._stage_reporter(task)
        report("enumerating")

        assert task.states == [("PROGRESS", {"stage": "enumerating"})]

    def test_the_payload_stays_json_serializable(self):
        import json

        class FakeTask:
            def update_state(self, state, meta):
                json.dumps(meta)

        celery_worker._stage_reporter(FakeTask())("loading")


# Run in a fresh interpreter: forking a process that has already used joblib
# leaves the child holding a broken handle to the parent's worker pool. The
# script shuts joblib's workers down, as they would otherwise hold its output
# pipe open until their idle timeout.
_POOL_SCRIPT = """
import warnings

from billiard.pool import Pool
from joblib import Parallel, delayed
from joblib.externals.loky import get_reusable_executor

from healer.web.celery_worker import allow_child_processes


def fell_back(_):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        Parallel(n_jobs=2, backend="loky")(delayed(abs)(i) for i in range(4))
    get_reusable_executor().shutdown(wait=True)
    return any("n_jobs=1" in str(w.message) for w in caught)


with Pool(1, initializer={initializer}) as pool:
    print(pool.apply(fell_back, (0,)))
"""


def _joblib_falls_back_in_a_pool_process(initializer: str) -> bool:
    import subprocess
    import sys

    result = subprocess.run(
        [sys.executable, "-c", _POOL_SCRIPT.format(initializer=initializer)],
        capture_output=True,
        text=True,
        timeout=120,
        check=True,
    )
    return result.stdout.strip().splitlines()[-1] == "True"


class TestChildProcesses:
    def test_jobs_keep_their_workers_inside_a_pool_process(self):
        assert not _joblib_falls_back_in_a_pool_process("allow_child_processes")

    def test_without_the_hook_joblib_falls_back_to_one_worker(self):
        assert _joblib_falls_back_in_a_pool_process("None")
