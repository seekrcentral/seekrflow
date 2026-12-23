"""
check.py

Run pre-simulation and post-simulation checks for each system.
"""

import os
import sys
import glob
import argparse

import seekr.modules.check as seekr_check
import seekr.modules.structures as seekr_structures

import seekrflow.modules.base as base
import seekrflow.modules.structures as structures
import seekrflow.modules.client.structures as client_structures
import seekrflow.modules.client.start as client_start

TRAJECTORY_GLOBS = (
    "*swarm_*.dcd",
    "*swarm_*.xtc",
    "*swarm_*.pdb",
)
BD_RESULTS_GLOB = "results*.xml"


def _nonempty_matches(directory: str, pattern: str) -> list[str]:
    """
    Return non-empty files under directory that match pattern.
    """
    matches = glob.glob(
        os.path.join(
            directory, "**", pattern),
        recursive=True)
    return [
        path for path in matches
        if os.path.isfile(path) and os.path.getsize(path) > 0
    ]


def simulation_outputs_exist(model_directory: str) -> bool:
    """
    True if MD trajectories or BD result files exist under the model directory.
    """
    for pattern in TRAJECTORY_GLOBS:
        if _nonempty_matches(model_directory, pattern):
            return True
    if _nonempty_matches(model_directory, BD_RESULTS_GLOB):
        return True
    return False


def _load_prepared_model(
        seekrflow: structures.Seekrflow,
        ) -> seekr_structures.Seekr_model:
    """
    Load the prepared model.json for one system.
    """
    if seekrflow.work_directory is not None:
        seekrflow.work_directory = os.path.abspath(
            seekrflow.work_directory)
        os.chdir(seekrflow.work_directory)
    root_directory = str(seekrflow.get_root_directory())
    model_filename = os.path.join(
        root_directory, "model.json")
    if not os.path.isfile(model_filename):
        raise FileNotFoundError(
            f"No prepared model for system {seekrflow.name!r}: "
            f"{model_filename} does not exist. Run prepare for this "
            f"system before check.py.")
    return seekr_structures.load_model(model_filename)


def check(batch: client_structures.Batch) -> bool:
    """
    Run pre- and post-simulation checks for each system in the batch.

    Returns True if every non-skipped system passed.
    """
    curdir = os.getcwd()
    if batch.batch_directory is not None:
        os.chdir(batch.batch_directory)
    results: list[tuple[str, bool]] = []
    try:
        for seekrflow, batch_system in zip(
                batch.create_seekrflow_objects(), batch.systems):
            if batch_system.skip:
                print(f"Skipping system {batch_system.name}.")
                continue
            print(f"Checking system {seekrflow.name}...")
            if seekrflow.work_directory:
                base.log_invocation_metadata(
                    seekrflow.work_directory, "check")
            try:
                model = _load_prepared_model(seekrflow)
                seekr_check.check_pre_simulation_all(model)
                if simulation_outputs_exist(model.directory):
                    seekr_check.check_post_simulation_all(model)
                else:
                    print(
                        "No simulation trajectories or BD results found; "
                        "skipping post-simulation checks.")
            except Exception as exc:
                results.append((seekrflow.name, False))
                print(f"Checks failed for system {seekrflow.name}: {exc}")
            else:
                results.append((seekrflow.name, True))
                print(f"Checks passed for system {seekrflow.name}.")
            if batch.batch_directory is not None:
                os.chdir(batch.batch_directory)
            else:
                os.chdir(curdir)
    finally:
        os.chdir(curdir)

    print("Check summary:")
    all_passed = True
    for name, passed in results:
        status = "passed" if passed else "failed"
        print(f"  {name}: {status}")
        if not passed:
            all_passed = False
    return all_passed


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run pre-simulation and post-simulation checks "
        "for each system.")
    parser.add_argument(
        "input_json", metavar="INPUT_JSON", type=str,
        help="Input JSON file containing the job specification.")
    args = vars(parser.parse_args())
    input_json = args.get("input_json")
    if not os.path.exists(input_json):
        raise FileNotFoundError(
            f"Input JSON file {input_json} does not exist.")

    if client_start.input_is_batch_file(input_json):
        batch = client_structures.Batch.load_batch_file(input_json)
    else:
        seekrflow = structures.load_seekrflow(input_json)
        work_dir = os.path.abspath(
            os.path.expanduser(seekrflow.work_directory))
        seekrflow.make_work_directory(work_dir)
        batch = client_start.make_batch_from_single_seekrflow(seekrflow)
    all_passed = check(batch)
    if not all_passed:
        sys.exit(1)


if __name__ == "__main__":
    main()
