"""
modules/remote_interfaces/orbit.py

Submit workflow via Orbit.
"""

import os
import time
import typing

import seekrflow.modules.remote_interfaces.base as remote_interface_base

URL_FILE = os.path.expanduser('~/.radical/orbit/broker.url')
TERMINAL_STATES = {"COMPLETED", "FAILED", "CANCELED", "CANCELLED"}

def resolve_url(url: str | None) -> str:
    """
    
    Broker URL: url > $RADICAL_ORBIT_BROKER_URL > ~/.radical/orbit/broker.url.

    ORBIT itself only honours the first two; the file is a convenience of
    this script.
    """
    if url:
        return url
    env = os.environ.get('RADICAL_ORBIT_BROKER_URL')
    if env:
        return env
    if os.path.isfile(URL_FILE):
        with open(URL_FILE) as f:
            url = f.read().strip()
        if url:
            return url
    raise ValueError("No broker URL. Pass --url https://<broker-host>:8000, or\n"
             "  export RADICAL_ORBIT_BROKER_URL=https://<broker-host>:8000, or\n"
             f"  echo https://<broker-host>:8000 > {URL_FILE}")

def pick_endpoint(
        rt: "radical.orbit.EndpointRuntime",
        wanted: str | None
        ) -> str:
    """
    Pick an endpoint from the runtime.
    """
    topo = rt.topology()
    endpoints = {name: info for name, info in topo.items() 
                 if info.get("role") == "endpoint"}
    if not endpoints:
        raise ValueError("No endpoints found")
    
    with_psij = [n for n, i in endpoints.items() 
                 if "psij" in i.get("plugins", {})]
    if wanted:
        if wanted not in endpoints:
            raise ValueError(f"Endpoint {wanted} not found")
        if wanted not in with_psij:
            raise ValueError(f"Endpoint {wanted} does not have 'psij' plugin loaded")
        return wanted
    
    if not with_psij:
        raise ValueError("No endpoints support PSIJ")
    return with_psij[0]

def show_sysinfo(
        rt: "radical.orbit.EndpointRuntime", 
        eid: str) -> None:
    """
    Show remote system info.
    """
    plugins = rt.topology().get(eid, {}).get("plugins") or {}
    if 'sysinfo' not in plugins:
        raise ValueError(f"Endpoint {eid} does not have 'sysinfo' plugin loaded. Skipping.")
        return

    m = rt.get_plugin(eid, "sysinfo").get_metrics()
    system = m.get("system", {})
    cpu = m.get("cpu", {})
    mem = m.get("memory", {})
    gpus = m.get("gpus") or m.get("gpu") or []
    print(f"    Hostname : {system.get('hostname')}")
    print(f"    Kernel   : {system.get('kernel')}")
    print(f"    CPU      : {cpu.get('model')}"
          f"({cpu.get('cores_physical')} phys / {cpu.get('cores_logical')} log)")
    if isinstance(mem, dict) and mem.get('total'):
        print(f"   Memory   : {int(mem['total']) / 2**30:.1f} GiB total")
    if isinstance(gpus, list) and gpus:
        print(f"   GPUs     : {len(gpus)}")

def run_job(
        psij, 
        job_spec: dict, 
        executor: str, 
        timeout: float,
        poll: float = 2.0,
        silent: bool = False,
        ) -> dict:
    """
    Submit a job through the psij plugin and wait until it finishes.

    Returns the final status dict (which includes `stdout` and `stderr`).
    """
    res    = psij.submit_job(job_spec, executor)
    job_id = res['job_id']
    if not silent:
        print(f"   submitted: job_id={job_id}  native_id={res.get('native_id')}")

    t0, last = time.time(), None
    while True:
        st    = psij.get_job_status(job_id)
        state = st['state']
        if state != last:
            if not silent:
                print(f"   state: {state:<10} (t+{time.time() - t0:5.1f}s)")
            last = state
        if state in TERMINAL_STATES:
            return st
        if time.time() - t0 > timeout:
            print(f"   timeout after {timeout}s; cancelling job {job_id}")
            psij.cancel_job(job_id)
            return psij.get_job_status(job_id)
        time.sleep(poll)

def _psij(
        endpoint_name: str,
        broker_url: str | None,
        cert_path: str | None = None,
        token_path: str | None = None,
        sid: str | None = None,
        ) -> tuple["radical.orbit.EndpointRuntime", "radical.orbit.PSIJ"]:
    """
    Open a PSI/J client. Batch jobs use a persistent session so a later
    client can reconnect with the saved session id. ttl=0 means the
    session does not expire while this client is disconnected.
    """
    from radical.orbit import EndpointRuntime
    url = resolve_url(broker_url)
    rt = EndpointRuntime(broker_url=url, cert=cert_path, token=token_path)
    rt.start(wait=True)
    try:
        eid = pick_endpoint(rt, endpoint_name)
        session_kwargs = {"ttl": 0}
        if sid:
            session_kwargs["sid"] = sid
        psij = rt.get_plugin(eid, "psij", **session_kwargs)
    except Exception:
        rt.stop()
        raise
    return rt, psij

def submit_batch_jobs(
        endpoint_name: str,
        broker_url: str | None,
        job_specs: list[dict],
        executor: str,
        cert_path: str | None = None,
        token_path: str | None = None,
        ) -> dict:
    """
    Submit every spec on one PSI/J session and return that session id
    plus the job ids. Does not wait for the jobs to finish.
    """
    rt, psij = _psij(endpoint_name, broker_url, cert_path, token_path)
    job_ids = []
    try:
        for job_spec in job_specs:
            job_ids.append(psij.submit_job(job_spec, executor)["job_id"])
        sid = psij.sid
    except Exception:
        for job_id in job_ids:
            try:
                psij.cancel_job(job_id)
            except Exception:
                pass
        raise
    finally:
        rt.stop()
    return {"sid": sid, "job_ids": job_ids}

def batch_job_status(
        endpoint_name: str,
        broker_url: str | None,
        job_ids: list[str],
        cert_path: str | None = None,
        token_path: str | None = None,
        sid: str | None = None,
        ) -> dict:
    """
    Return {psij_job_id: state} for each id in the session that submitted them.
    """
    if not sid:
        raise ValueError("Orbit status requires the PSI/J session id")
    rt, psij = _psij(
        endpoint_name, broker_url, cert_path, token_path, sid=sid)
    states = {}
    try:
        for job_id in job_ids:
            states[job_id] = psij.get_job_status(job_id).get("state")
    finally:
        rt.stop()
    return states

def cancel_batch_jobs(
        endpoint_name: str,
        broker_url: str | None,
        job_ids: list[str],
        cert_path: str | None = None,
        token_path: str | None = None,
        sid: str | None = None,
        ) -> None:
    if not sid:
        raise ValueError("Orbit cancel requires the PSI/J session id")
    rt, psij = _psij(
        endpoint_name, broker_url, cert_path, token_path, sid=sid)
    errors = []
    try:
        for job_id in job_ids:
            try:
                psij.cancel_job(job_id)
            except Exception as error:
                errors.append(f"{job_id}: {error}")
    finally:
        rt.stop()
    if errors:
        raise RuntimeError("Orbit cancel failed for " + "; ".join(errors))

def submit_remote_workload_with_orbit(
        resource_name: str,
        workload: typing.Any,
        endpoint_name: str,
        broker_url: str | None,
        manager_payload: dict,
        cert_path: str | None = None,
        token_path: str | None = None,
        silent: bool = False,
        ) -> dict:
    """
    Submit a workload to Orbit.
    """
    from radical.orbit import EndpointRuntime
    url = resolve_url(broker_url)
    rt = EndpointRuntime(broker_url=url, cert=cert_path, token=token_path)
    rt.start(wait=True)
    try: 
        # pick and endpoint
        eid = pick_endpoint(rt, endpoint_name)

        # Remote system info
        if not silent:
            try:
                show_sysinfo(rt, eid)
            except Exception as e:
                print(f"Warning: failed to show system info: {e}")
        
        psij = rt.get_plugin(eid, 'psij')
        
        def on_notification(
                endpoint: str, 
                plugin: str, 
                topic: str, 
                data: dict) -> None:
            """
            Called asynchronously when the endpoint pushes a job-state change.
            """
            state = data.get("state") if isinstance(data, dict) else None
            job   = data.get("job_id") if isinstance(data, dict) else None
            if not silent:
                print(f"   [notify] {endpoint}/{plugin} {topic}: job={job} state={state}")

        psij.register_notification_callback(on_notification)

        command = remote_interface_base.build_python_c_command(
            workload, [manager_payload])
        spec = {
            "executable": "/bin/bash",
            "arguments": ["-lc", command],
        }
        status = run_job(psij, spec, "local", timeout=120.0, poll=0.5, silent=silent)
        if status.get("state") != "COMPLETED":
            raise RuntimeError(
                f"Orbit workload {resource_name!r} ended {status.get('state')}. "
                f"stdout={status.get('stdout')!r} stderr={status.get('stderr')!r}")
        return remote_interface_base.parse_workflow_stdout(
            status.get("stdout") or "",
            status.get("stderr") or "",
            transport_label="orbit",
        )
        # Run SLURM or other code

    finally:
        rt.stop()
