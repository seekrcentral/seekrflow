import json

from seekrflow.modules import structures
from seekrflow.modules.workload_managers import orbit as workload_orbit


def _resource():
    return structures.Resource_remote_orbit(
        name="delta",
        remote_working_directory="/remote/work",
        executor="slurm",
        queue="gpu",
        remote_interface=structures.Remote_interface_orbit(
            endpoint="delta"),
        transfer_settings=structures.Transfer_settings_none(),
    )


def test_submit_orbit_job_stores_one_id_per_index(monkeypatch, tmp_path):
    submitted = []

    def fake_submit_workload(resource, workload, payload, silent=False):
        return workload((payload,))

    def fake_batch(endpoint, broker_url, job_specs, executor, cert_path=None, token_path=None):
        job_ids = []
        for job_spec in job_specs:
            submitted.append((executor, job_spec["arguments"][1]))
            job_ids.append(f"psij-{len(submitted)}")
        return {"sid": "session-1", "job_ids": job_ids}

    monkeypatch.setattr(
        "seekrflow.modules.workload_managers.remote_local.submit_workload",
        fake_submit_workload)
    monkeypatch.setattr(
        "seekrflow.modules.remote_interfaces.orbit.submit_batch_jobs",
        fake_batch)

    root = tmp_path / "model"
    root.mkdir()
    result = workload_orbit.submit_orbit_job(
        _resource(),
        {
            "root_dir": str(root),
            "runner_files": {"job.py": "print('job')\n", "structures.py": ""},
            "job_specs": [
                {"array_index": 0, "internal_id": 0},
                {"array_index": 1, "internal_id": 0},
            ],
            "resource_payload": {
                "executor": "slurm",
                "queue": "gpu",
                "account": "",
                "reservation": None,
                "nodes": 1,
                "cpus": 4,
                "gpus_per_task": None,
                "memory_mb": None,
                "time_limit": "00:30:00",
                "custom_attributes": {},
                "worker_init": "",
                "job_name": "my_run_eq",
            },
        },
    )

    assert result["success"] is True
    assert result["internal_id"] == 0
    assert result["job_id"] == "0"
    assert len(submitted) == 2
    assert submitted[0][0] == "slurm"
    info = json.loads((root / ".batch_runner" / "batch_info_0.json").read_text())
    assert info["psij_job_ids"] == {"0": "psij-1", "1": "psij-2"}
    assert info["psij_sid"] == "session-1"


def test_orbit_status_maps_psij_states(monkeypatch, tmp_path):
    batch = tmp_path / ".batch_runner"
    states = tmp_path / ".stage_states"
    batch.mkdir()
    states.mkdir()
    (batch / "batch_info_3.json").write_text(json.dumps({
        "internal_id": 3,
        "job_name": "my_run_eq",
        "psij_job_ids": {"0": "job-a", "1": "job-b"},
        "psij_sid": "session-3",
    }))
    seen = {}
    (states / "stage_state_3_0_0.json").write_text(json.dumps({
        "state": "started",
        "finished": False,
        "stage_anchor_swarm_progress_list": [[0, 1, None, 0.4]],
    }))

    def fake_submit_workload(resource, workload, payload, silent=False):
        return workload((payload,))

    monkeypatch.setattr(
        "seekrflow.modules.workload_managers.remote_local.submit_workload",
        fake_submit_workload)
    def fake_status(endpoint, broker_url, job_ids, cert_path=None, token_path=None, sid=None):
        seen["sid"] = sid
        seen["job_ids"] = list(job_ids)
        return {"job-a": "ACTIVE", "job-b": "COMPLETED"}

    monkeypatch.setattr(
        "seekrflow.modules.remote_interfaces.orbit.batch_job_status",
        fake_status,
    )

    result = workload_orbit.orbit_status(
        _resource(),
        {"system_payloads": {"my_run": {
            "root_dir": str(tmp_path),
            "jobs": [{
                "internal_id": 3,
                "job_id": "3",
                "stage_indices": [0],
                "array_indices": [0, 1],
            }],
        }}},
    )
    members = result["payload"]["my_run"]["3"]["manager_dicts_by_array_index"]
    assert members["0"]["state"] == "running"
    assert members["1"]["state"] == "failed"
    progress = result["payload"]["my_run"]["3"]["stage_dicts_by_stage_index"][0]
    assert progress["stage_anchor_swarm_progress_list"] == [[0, 1, None, 0.4]]
    assert seen["sid"] == "session-3"
    assert seen["job_ids"] == ["job-a", "job-b"]


def test_orbit_cancel_reconnects_to_saved_session(monkeypatch, tmp_path):
    batch = tmp_path / ".batch_runner"
    batch.mkdir()
    (batch / "batch_info_3.json").write_text(json.dumps({
        "internal_id": 3,
        "job_name": "my_run_eq",
        "psij_job_ids": {"0": "job-a", "1": "job-b"},
        "psij_sid": "session-3",
    }))
    seen = {}

    def fake_submit_workload(resource, workload, payload, silent=False):
        return workload((payload,))

    def fake_cancel(endpoint, broker_url, job_ids, cert_path=None, token_path=None, sid=None):
        seen["sid"] = sid
        seen["job_ids"] = list(job_ids)

    monkeypatch.setattr(
        "seekrflow.modules.workload_managers.remote_local.submit_workload",
        fake_submit_workload)
    monkeypatch.setattr(
        "seekrflow.modules.remote_interfaces.orbit.cancel_batch_jobs",
        fake_cancel,
    )

    result = workload_orbit.orbit_cancel(
        _resource(),
        {"system_payloads": {"my_run": {
            "root_dir": str(tmp_path),
            "jobs": [{
                "internal_id": 3,
                "job_id": "3",
                "stage_indices": [0],
                "array_indices": [0, 1],
            }],
        }}},
    )
    assert result["success"] is True
    assert seen["sid"] == "session-3"
    assert seen["job_ids"] == ["job-a", "job-b"]