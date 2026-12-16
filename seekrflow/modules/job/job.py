"""
modules/job/job.py

This script will be run from within the SLURM/PBS/AWS/local etc. job. 
It will take a JobSpec JSON file as input and be responsible for:
- Running the seekr calculation
- Monitoring the progress of the calculation - updating a state json file.
- Provide a potential launch point for Dragon HPC or AI.

The orchestration of these tasks is handled by radical asyncflow.
"""


import os
import time
import json
import pathlib
import asyncio
import argparse
from concurrent.futures import ProcessPoolExecutor

from radical.asyncflow import WorkflowEngine
from rhapsody.backends import ConcurrentExecutionBackend #, DragonExecutionBackend?

try: 
    from .structures import JobSpec, RunUnit
except ImportError:
    from structures import JobSpec, RunUnit

def device_index_for_slot(
        slot: int, 
        gpu_indices: list[int] | None
        ) -> str:
    """
    Map a concurrency slot onto a CUDA device after CUDA_VISIBLE_DEVICES
    remapping. Slot 0 uses visible GPU 0, slot 1 uses visible GPU 1, and
    extra slots wrap when mps > 1.
    """
    n_gpus = len(gpu_indices) if gpu_indices else 1
    return str(slot % n_gpus)



async def status_job_writer_loop(
        job_spec: JobSpec,
        stop_event: asyncio.Event,
        ) -> None:
    import seekr.modules.structures as structures
    import seekr.status as seekr_status
    model_filename = os.path.join(job_spec.remote_root_dir, "model.json")
    assert os.path.exists(model_filename), f"Model file does not exist: {model_filename}"
    model = structures.load_model(str(model_filename))
    instruction = "progress"
    stage_states = []
    stage_infos = []
    stage_state_paths = []
    for i, stage_spec in enumerate(job_spec.stage_specs):
        stage_state_path = pathlib.Path(job_spec.remote_root_dir) \
            / ".stage_states" \
            / f"stage_state_{job_spec.internal_id}_{stage_spec.stage_index}_{job_spec.array_index}.json"
        stage_state_path.parent.mkdir(exist_ok=True)
        stage_state_paths.append(stage_state_path)
        stage_state = job_spec.get_stage_state(i)
        stage_info = job_spec.get_stage_info(i)
        stage_states.append(stage_state)
        stage_infos.append(stage_info)

    while True:
        # Write the status snaphots
        for i, stage_spec in enumerate(job_spec.stage_specs):
            stage_info = stage_infos[i]
            stage_state = stage_states[i]
            start_by_key = {
                (stage_id, anchor_id, swarm_id): step
                for stage_id, anchor_id, swarm_id, step in (
                    stage_state.stage_anchor_swarm_starting_step_list or []
                )
            }

            first_by_key = {
                (stage_id, anchor_id, swarm_id): stamp
                for stage_id, anchor_id, swarm_id, stamp in (
                    stage_state.stage_anchor_swarm_time_of_first_progress_list or []
                )
            }
            stage_state_path = stage_state_paths[i]
            stage_anchor_swarm_progress_list = []
            stage_anchor_swarm_current_step_list = []
            stage_anchor_swarm_total_steps_list = []
            stage_anchor_swarm_time_of_last_progress_list = []
            max_progress = 0.0
            stage_this_job_finished = True
            scope = "unpartitioned"
            for model_stage in model.stages:
                if getattr(model_stage, "index", None) == stage_info.stage_index:
                    scope = getattr(model_stage, "scope", "unpartitioned")
                    break

            for run_unit in job_spec.run_units:
                message_dict = seekr_status.status(
                        model,
                        instruction,
                        stage_arg=stage_info.stage_index,
                        anchor_arg=str(run_unit.anchor),
                        swarm_id=run_unit.swarm_id,
                        print_json=True,
                    )
                progress = message_dict.get("progress") or {}
                stage_state_dict = progress.get(stage_info.stage_index) \
                    or progress.get(str(stage_info.stage_index)) or {}
                if not stage_state_dict:
                    stage_this_job_finished = False
                    continue
                anchors = stage_state_dict.get("anchors") or {}
                if run_unit.anchor == "any" and scope == "partitioned":
                    entries = [
                        (int(key) if str(key).isdigit() else key, value)
                        for key, value in anchors.items()
                        if key != "unpartitioned" and isinstance(value, dict)
                    ]
                    if not entries:
                        stage_this_job_finished = False
                        continue
                else:
                    anchor_key = (
                        "unpartitioned" if run_unit.anchor == "any"
                        else str(run_unit.anchor)
                    )
                    entries = [(run_unit.anchor, anchors.get(anchor_key) or {})]


                for anchor, stage_anchor_dict in entries:
                    key = (stage_info.stage_index, anchor, run_unit.swarm_id)
                    if run_unit.swarm_id is None:
                        stage_swarm_dict = stage_anchor_dict
                    else:
                        stage_swarm_dict = (stage_anchor_dict.get("swarms") or {}).get(
                            str(run_unit.swarm_id)) or {}
                    if not stage_swarm_dict or (
                            "progress" not in stage_swarm_dict
                            and "finished" not in stage_swarm_dict):
                        stage_this_job_finished = False
                        continue
                    # Now we have the information specific to this stage/anchor/swarm
                    swarm_attained = stage_swarm_dict.get("finished", False)
                    if not swarm_attained:
                        stage_this_job_finished = False
                    swarm_progress = stage_swarm_dict.get("progress", 0.0)
                    swarm_current_step = stage_swarm_dict.get("current_step", None)
                    swarm_total_steps = stage_swarm_dict.get("total_steps", None)
                    if swarm_current_step is None or swarm_total_steps is None:
                        # Handle the BD situation
                        swarm_current_step = stage_swarm_dict.get("trajectories_completed")
                        swarm_total_steps = stage_swarm_dict.get("trajectories_needed")
                    stage_anchor_swarm_progress \
                        = (stage_info.stage_index, anchor, run_unit.swarm_id, swarm_progress)
                    if swarm_current_step is not None and swarm_total_steps is not None:
                        # Then this completion criteria can know steps in advance
                        if (swarm_current_step >= 0) and (key not in start_by_key):
                            start_by_key[key] = swarm_current_step
                        
                        stage_anchor_swarm_current_step \
                            = (stage_info.stage_index, anchor, run_unit.swarm_id, swarm_current_step)
                        stage_anchor_swarm_total_steps \
                            = (stage_info.stage_index, anchor, run_unit.swarm_id, swarm_total_steps)
                        stage_anchor_swarm_current_step_list.append(stage_anchor_swarm_current_step)
                        stage_anchor_swarm_total_steps_list.append(stage_anchor_swarm_total_steps)
                    
                    if swarm_progress > 0.0:
                        
                        if key not in first_by_key:
                            first_by_key[key] = time.time()

                        stage_anchor_swarm_time_of_last_progress \
                            = (stage_info.stage_index, anchor, run_unit.swarm_id, time.time())
                        stage_anchor_swarm_time_of_last_progress_list.append(
                            stage_anchor_swarm_time_of_last_progress)

                    stage_anchor_swarm_progress_list.append(stage_anchor_swarm_progress)
                    max_progress = max(max_progress, swarm_progress)

            stage_state.finished = stage_this_job_finished
            if stage_this_job_finished:
                stage_state.state = "completed"
            elif max_progress > 0.0:
                stage_state.state = "started"
            else:
                stage_state.state = "unstarted"

            stage_state.stage_anchor_swarm_progress_list = stage_anchor_swarm_progress_list
            
            stage_state.stage_anchor_swarm_starting_step_list = [
                (stage_id, anchor, swarm, step)
                for (stage_id, anchor, swarm), step in start_by_key.items()
            ]
            
            if len(stage_anchor_swarm_current_step_list) > 0:
                stage_state.stage_anchor_swarm_current_step_list = stage_anchor_swarm_current_step_list
            else:
                stage_state.stage_anchor_swarm_current_step_list = None
            if len(stage_anchor_swarm_total_steps_list) > 0:
                stage_state.stage_anchor_swarm_total_steps_list = stage_anchor_swarm_total_steps_list
            else:
                stage_state.stage_anchor_swarm_total_steps_list = None
            
            stage_state.stage_anchor_swarm_time_of_first_progress_list = [
                (stage_id, anchor, swarm, stamp)
                for (stage_id, anchor, swarm), stamp in first_by_key.items()
            ]
            
            if len(stage_anchor_swarm_time_of_last_progress_list) > 0:
                stage_state.stage_anchor_swarm_time_of_last_progress_list = stage_anchor_swarm_time_of_last_progress_list
            else:
                stage_state.stage_anchor_swarm_time_of_last_progress_list = None
            stage_state.save(path=stage_state_path)
        # wait for the next write interval
        if stop_event.is_set():
            break
        try:
            await asyncio.wait_for(
                stop_event.wait(), job_spec.status_write_interval)
        except asyncio.TimeoutError:
            pass
    return

def format_id_selection(ids, separator: str) -> str | None:
    """
    Sorted ids with runs collapsed: [0, 2, 3] -> "0,2-3" (or "0+2-3").
    A lone "any" or None is returned unchanged.
    """
    ids = set(ids)
    if ids in ({"any"}, {None}):
        return ids.pop()
    spans: list[list[int]] = []
    for value in sorted(ids):
        if spans and value == spans[-1][1] + 1:
            spans[-1][1] = value
        else:
            spans.append([value, value])
    return separator.join(
        str(start) if start == end else f"{start}-{end}"
        for start, end in spans)

def seekr_selections(units: list[RunUnit]) -> list[tuple[str, str | None]]:
    """
    (anchor_arg, swarm_id) for each seekr.run call covering these units.
    Seekr runs every selected anchor with every selected swarm, so anchors
    share a call only when their swarm sets match.
    """
    swarms_by_anchor: dict = {}
    for unit in units:
        swarms_by_anchor.setdefault(unit.anchor, set()).add(unit.swarm_id)
    anchors_by_swarms: dict = {}
    for anchor, swarms in swarms_by_anchor.items():
        anchors_by_swarms.setdefault(frozenset(swarms), []).append(anchor)
    return [
        (format_id_selection(anchors, ","), format_id_selection(swarms, ","))
        for swarms, anchors in anchors_by_swarms.items()]

def slot_waves(units: list[RunUnit], width: int, pack: bool) -> list[list[list[RunUnit]]]:
    """
    Waves of per-process unit lists. Packed, there is one wave and each
    slot runs its units back to back in one process.
    """
    if pack:
        return [[units[slot::width] for slot in range(width)]]
    return [[[unit] for unit in units[start:start + width]]
            for start in range(0, len(units), width)]

def _next_restart_index(
        root_dir: pathlib.Path,
        stage_name: str,
        stage_index: int,
        anchor: int | str,
        swarm_id: int,
        ) -> int:
    """
    Next SEEKR restart index for this swarm: checkpoint restart_index + 1,
    or 1 when no checkpoint exists.
    """
    stage_dir_name = f"stage_{stage_index}_{stage_name}"
    checkpoint_name = f"checkpoint_information.swarm_{swarm_id}.json"
    anchor_dir = None if anchor == "any" else f"anchor_{int(anchor):04d}"
    best = None
    for path in root_dir.rglob(checkpoint_name):
        if path.parent.name != stage_dir_name:
            continue
        if anchor_dir is not None and anchor_dir not in path.parts:
            continue
        try:
            with open(path, "r") as f:
                restart_index = int(json.load(f).get("restart_index", 1))
        except (OSError, json.JSONDecodeError, TypeError, ValueError):
            continue
        candidate = restart_index + 1
        if best is None or candidate > best:
            best = candidate
    return 1 if best is None else best

def stage_log_path(
        root_dir: str | pathlib.Path,
        stage_name: str,
        stage_index: int,
        units: list[RunUnit],
        ) -> pathlib.Path:
    """
    Path for the seekr stdout of one process running these units. Never
    returns a path that already exists, so a new swarm or restart does not
    truncate an earlier log.
    """
    root_dir = pathlib.Path(root_dir)
    log_dir = pathlib.Path(os.path.join(root_dir, "logs"))
    log_dir.mkdir(exist_ok=True)
    anchors = format_id_selection([unit.anchor for unit in units], "+")
    swarms = format_id_selection([unit.swarm_id for unit in units], "+")
    prefix = stage_name if anchors == "any" else f"{stage_name}_anchor_{anchors}"
    if swarms is None:
        prefix, suffix, index = f"{prefix}_run_", ".out", 1
    else:
        prefix, suffix = f"{prefix}_swarm_{swarms}_restart_", "_run.out"
        index = max(
            _next_restart_index(
                root_dir, stage_name, stage_index, unit.anchor, unit.swarm_id)
            for unit in units)
    while True:
        path = log_dir / f"{prefix}{index}{suffix}"
        if not path.exists():
            return path
        index += 1

async def do_job(
        job_spec: JobSpec,
        ) -> None:
    backend = await ConcurrentExecutionBackend(ProcessPoolExecutor())
    flow = await WorkflowEngine.create(backend=backend)

    if job_spec.telemetry_poll_interval is not None:
        telemetry_dir = pathlib.Path(job_spec.remote_root_dir) \
            / ".telemetry" / f"{job_spec.internal_id}_{job_spec.array_index}"
        telemetry = await flow.start_telemetry(
            resource_poll_interval=job_spec.telemetry_poll_interval,
            checkpoint_interval=job_spec.telemetry_poll_interval,
            checkpoint_path=telemetry_dir)
    else:
        telemetry = None

    @flow.function_task
    async def run_stage(*args):
        """
        Run a single stage of the job.
        """
        import sys
        import subprocess
        list_index = args[0]
        stage_spec = job_spec.stage_specs[list_index]
        stage_index = stage_spec.stage_index
        
        model_filename = os.path.join(job_spec.remote_root_dir, "model.json")
        assert os.path.exists(model_filename), f"Model file does not exist: {model_filename}"
        for wave in slot_waves(
                job_spec.run_units, job_spec.concurrency, job_spec.pack):
            procs = []
            for slot, slot_units in enumerate(wave):
                output_file_path = stage_log_path(
                    job_spec.remote_root_dir,
                    stage_spec.stage_name,
                    stage_index,
                    slot_units,
                )
                device_index = device_index_for_slot(slot, job_spec.gpu_indices)
                code = (
                    "import seekr.modules.structures as structures;"
                    "import seekr.run as seekr_run;"
                    + "".join(
                        f"seekr_run.run("
                        f"structures.load_model('{model_filename}'), "
                        f"{stage_index}, {anchor_arg!r}, "
                        f"force_overwrite={stage_spec.force_overwrite}, "
                        f"swarm_id={swarm_arg!r}, "
                        f"device_index='{device_index}', "
                        f"benchmark={stage_spec.benchmark}, "
                        f"use_cuPotential={stage_spec.use_cuPotential});"
                        for anchor_arg, swarm_arg in seekr_selections(slot_units)))
                with open(output_file_path, "w") as f:
                    proc = subprocess.Popen(
                        [sys.executable, "-c", code],
                        stdout=f,
                        stderr=subprocess.STDOUT,
                    )
                procs.append(proc)
            
            for proc in procs:
                rc = proc.wait()
                if rc != 0:
                    raise RuntimeError(
                        f"seekr exited with code {rc}; output is {output_file_path}")
                
        await asyncio.sleep(1)
        return

    # Launch all the stage runs
    stage_tasks = []
    last_stage_task = None
    for list_index, stage_spec in enumerate(job_spec.stage_specs):
        stage_task = run_stage(list_index, last_stage_task)
        stage_tasks.append(stage_task)
        last_stage_task = stage_task
    # Create the monitor loop
    stop_event = asyncio.Event()
    status_writer_task = asyncio.create_task(
        status_job_writer_loop(job_spec, stop_event))
    try:
        await asyncio.gather(*stage_tasks)
    finally:
        stop_event.set()
        await status_writer_task
    
    #await finish_all_stages_successful()
    if telemetry is not None:
        await telemetry.stop()
    await flow.shutdown()
    return # The full stage state?

def main():
    parser = argparse.ArgumentParser(
        description="Script running interior to a remote/cloud Seekrflow job.")
    parser.add_argument(
        "job_spec", help="The path to the JobSpec JSON file.")
    args = parser.parse_args()
    job_spec = args.job_spec

    job_spec_path = pathlib.Path(job_spec)
    assert job_spec_path.exists(), f"JobSpec file does not exist: {job_spec_path}"
    job_spec = JobSpec.load(job_spec_path)
    asyncio.run(do_job(job_spec))

if __name__ == '__main__':
    main()