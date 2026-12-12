"""
modules/remote_interfaces/orbit.py

Submit workflow via Orbit.
"""

import os
import typing

URL_FILE = os.path.expanduser('~/.radical/orbit/broker.url')
TERMINAL_STATES = {"COMPLETED", "FAILED", "CANCELLED"}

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