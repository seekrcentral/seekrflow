"""
modules/workload_managers/orbit.py

ORBIT workload manager functions for remote job submission, status checking, 
and cancellation.
"""

import seekrflow.modules.structures as structures

_LIST_FIELDS = (
    "stage_anchor_swarm_progress_list",
    "stage_anchor_swarm_starting_step_list",
    "stage_anchor_swarm_current_step_list",
    "stage_anchor_swarm_total_steps_list",
    "stage_anchor_swarm_time_of_first_progress_list",
    "stage_anchor_swarm_time_of_last_progress_list",
)

def orbit_prepare_workload(args):
    import json
    import pathlib
    payload = args[0]
    root = pathlib.Path(payload["root_dir"])
    jobs = root / ".seekr_jobs"
    jobs.mkdir(parents=True, exist_ok=True)
    (root / ".batch_runner").mkdir(parents=True, exist_ok=True)
    existing = list((root / ".batch_runner").glob("batch_info_*.json"))
    internal_id = 0
    if existing:
        internal_id = max(int(path.stem.split("_")[-1]) for path in existing) + 1
    (jobs / "job.py").write_text(payload["runner_files"]["job.py"])
    (jobs / "structures.py").write_text(payload["runner_files"]["structures.py"])
    spec_paths = {}
    for spec in payload["job_specs"]:
        spec = dict(spec)
        spec["internal_id"] = internal_id
        index = spec["array_index"]
        path = jobs / f"job_spec_{internal_id}_{index}.json"
        path.write_text(json.dumps(spec, indent=2))
        spec_paths[str(index)] = str(path)
    info_path = root / ".batch_runner" / f"batch_info_{internal_id}.json"
    info = {
        "internal_id": internal_id,
        "job_name": payload["resource_payload"]["job_name"],
        "psij_job_ids": {},
        "psij_sid": None,
        "spec_paths": spec_paths,
    }
    info_path.write_text(json.dumps(info, indent=2))
    return {
        "success": True,
        "internal_id": internal_id,
        "batch_info_path": str(info_path),
        "spec_paths": spec_paths,
        "job_py": str(jobs / "job.py"),
    }

def orbit_record_job_ids(args):
    import json
    payload = args[0]
    with open(payload["batch_info_path"]) as handle:
        info = json.load(handle)
    info["psij_job_ids"] = payload["psij_job_ids"]
    info["psij_sid"] = payload["psij_sid"]
    with open(payload["batch_info_path"], "w") as handle:
        json.dump(info, handle, indent=2)
    return {"success": True}

def _batch_spec(
        resource_payload, 
        command, 
        directory):
    import seekrflow.modules.client.validation as client_validation
    attributes = {}
    if resource_payload.get("queue"):
        attributes["queue_name"] = resource_payload["queue"]
    if resource_payload.get("account"):
        attributes["account"] = resource_payload["account"]
    if resource_payload.get("reservation"):
        attributes["reservation_id"] = resource_payload["reservation"]
    attributes["duration"] = str(client_validation.time_limit_to_seconds(
        resource_payload["time_limit"]))
    resources = {
        "node_count": resource_payload["nodes"],
        "cpu_cores_per_process": resource_payload["cpus"],
    }
    if resource_payload.get("gpus_per_task"):
        resources["gpu_cores_per_process"] = resource_payload["gpus_per_task"]
    if resource_payload.get("memory_mb") is not None:
        resources["memory"] = int(resource_payload["memory_mb"]) * 1024 * 1024
    spec = {
        "executable": "/bin/bash",
        "arguments": ["-lc", command],
        "directory": directory,
        "attributes": attributes,
        "resources": resources,
    }
    if resource_payload.get("custom_attributes"):
        spec["custom_attributes"] = resource_payload["custom_attributes"]
    return spec

def submit_orbit_job(
        resource: structures.Resource_remote_base, 
        manager_payload: dict, 
        silent: bool = False,
        ) -> dict:
    from seekrflow.modules.workload_managers.remote_local import submit_workload
    import seekrflow.modules.remote_interfaces.orbit as remote_orbit
    prepared = submit_workload(
        resource, orbit_prepare_workload, manager_payload, silent)
    interface = resource.remote_interface
    resource_payload = manager_payload["resource_payload"]
    indexes = []
    specs = []
    for index, spec_path in prepared["spec_paths"].items():
        command = f"python {prepared['job_py']} {spec_path}"
        if resource_payload.get("worker_init"):
            command = f"{resource_payload['worker_init']}; {command}"
        indexes.append(str(index))
        specs.append(_batch_spec(
            resource_payload, command, manager_payload["root_dir"]))
    submitted = remote_orbit.submit_batch_jobs(
        interface.endpoint,
        interface.broker_url,
        specs,
        resource_payload["executor"],
        cert_path=interface.cert_path,
        token_path=interface.token_path,
    )
    psij_job_ids = dict(zip(indexes, submitted["job_ids"]))
    submit_workload(
        resource,
        orbit_record_job_ids,
        {
            "batch_info_path": prepared["batch_info_path"],
            "psij_job_ids": psij_job_ids,
            "psij_sid": submitted["sid"],
        },
        silent,
    )
    internal_id = prepared["internal_id"]
    return {
        "success": True,
        "error": None,
        "internal_id": internal_id,
        "job_id": str(internal_id),
        "job_name": resource_payload["job_name"],
    }

def orbit_collect_files(args):
    import json
    import pathlib
    payload = args[0]
    systems = {}
    for system_name, system in (payload.get("system_payloads") or {}).items():
        root = pathlib.Path(system["root_dir"])
        jobs_out = {}
        for job in system.get("jobs") or []:
            internal_id = job.get("internal_id", job.get("job_id"))
            info_path = root / ".batch_runner" / f"batch_info_{internal_id}.json"
            info = json.loads(info_path.read_text()) if info_path.exists() else {}
            stages = {}
            for stage_index in job.get("stage_indices") or []:
                for array_index in job.get("array_indices") or []:
                    path = (
                        root / ".stage_states"
                        / f"stage_state_{internal_id}_{stage_index}_{array_index}.json"
                    )
                    stages[f"{stage_index}:{array_index}"] = (
                        json.loads(path.read_text()) if path.exists() else None
                    )
            jobs_out[str(job.get("job_id"))] = {
                "psij_job_ids": info.get("psij_job_ids") or {},
                "psij_sid": info.get("psij_sid"),
                "stages": stages,
            }
        systems[system_name] = jobs_out
    return {"success": True, "systems": systems}
def _member_state(psij_state, stage_members):
    mapped = {
        "QUEUED": "queued",
        "ACTIVE": "running",
        "FAILED": "failed",
        "CANCELED": "cancelled",
        "CANCELLED": "cancelled",
        "COMPLETED": "completed",
    }.get(psij_state, "pending")
    if mapped != "completed":
        return mapped
    finished = bool(stage_members) and all(
        member and member.get("finished") and member.get("state") == "completed"
        for member in stage_members
    )
    return "completed" if finished else "failed"
def orbit_status(resource, manager_payload, silent=False):
    from seekrflow.modules.workload_managers.remote_local import submit_workload
    import seekrflow.modules.remote_interfaces.orbit as remote_orbit
    collected = submit_workload(
        resource, orbit_collect_files, manager_payload, silent)
    interface = resource.remote_interface
    ids_by_sid = {}
    for jobs in collected["systems"].values():
        for job in jobs.values():
            job_ids = list((job.get("psij_job_ids") or {}).values())
            if not job_ids:
                continue
            sid = job.get("psij_sid")
            if not sid:
                raise RuntimeError(
                    "Orbit batch record is missing the PSI/J session id")
            ids_by_sid.setdefault(sid, []).extend(job_ids)
    states = {}
    for sid, ids in ids_by_sid.items():
        states.update(remote_orbit.batch_job_status(
            interface.endpoint, interface.broker_url, ids,
            cert_path=interface.cert_path, token_path=interface.token_path,
            sid=sid,
        ))
    payload = {}
    for system_name, jobs in collected["systems"].items():
        by_job_id = {}
        for job_id, job in jobs.items():
            by_index = {}
            for index, psij_id in (job.get("psij_job_ids") or {}).items():
                members = [
                    stage for key, stage in job["stages"].items()
                    if key.split(":")[1] == str(index)
                ]
                by_index[str(index)] = {
                    "state": _member_state(states.get(psij_id), members),
                }
            stage_dicts = {}
            by_stage: dict[int, list] = {}
            for key, stage in job["stages"].items():
                stage_index = int(key.split(":")[0])
                by_stage.setdefault(stage_index, []).append(
                    stage or {"state": "unstarted", "finished": False})
            stage_dicts = {}
            for stage_index, members in by_stage.items():
                member_states = [member.get("state") or "unstarted" for member in members]
                if "error" in member_states:
                    state = "error"
                elif member_states and all(item == "completed" for item in member_states):
                    state = "completed"
                elif any(item in ("started", "completed") for item in member_states):
                    state = "started"
                else:
                    state = "unstarted"
                merged = {
                    "state": state,
                    "finished": all(bool(member.get("finished")) for member in members),
                }
                for field in _LIST_FIELDS:
                    combined = []
                    for member in members:
                        combined.extend(member.get(field) or [])
                    merged[field] = combined or None
                stage_dicts[stage_index] = merged
            by_job_id[job_id] = {
                "manager_dicts_by_array_index": by_index,
                "stage_dicts_by_stage_index": stage_dicts,
            }
        payload[system_name] = by_job_id
    return {"success": True, "error": None, "payload": payload}
    
def orbit_cancel(resource, manager_payload, silent=False):
    from seekrflow.modules.workload_managers.remote_local import submit_workload
    import seekrflow.modules.remote_interfaces.orbit as remote_orbit
    collected = submit_workload(
        resource, orbit_collect_files, manager_payload, silent)
    ids_by_sid = {}
    for jobs in collected["systems"].values():
        for job in jobs.values():
            job_ids = list((job.get("psij_job_ids") or {}).values())
            if not job_ids:
                continue
            sid = job.get("psij_sid")
            if not sid:
                raise RuntimeError(
                    "Orbit batch record is missing the PSI/J session id")
            ids_by_sid.setdefault(sid, []).extend(job_ids)
    for sid, ids in ids_by_sid.items():
        remote_orbit.cancel_batch_jobs(
            resource.remote_interface.endpoint,
            resource.remote_interface.broker_url,
            ids,
            cert_path=resource.remote_interface.cert_path,
            token_path=resource.remote_interface.token_path,
            sid=sid,
        )
    return {"success": True, "error": None}