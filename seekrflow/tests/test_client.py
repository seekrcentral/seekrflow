"""
Tests for seekrflow/client.py
"""

import pytest
import seekrflow.client as client_module
import seekrflow.modules.client.validation as client_validation
import seekrflow.modules.structures as structures
class _FakeSeekrflow:
    def __init__(self, resources):
        self.run_settings = structures.Run_settings(resources=list(resources))
class _FakeSystemRun:
    def __init__(self, resources):
        self.seekrflow = _FakeSeekrflow(resources)
class _FakeSession:
    def __init__(self, gpu_indices_by_resource, resources):
        self.gpu_indices_by_resource = gpu_indices_by_resource
        self.systemrun_objects = [_FakeSystemRun(resources)]

@pytest.mark.parametrize(
    "token, expected",
    [
        ("local:0", ("local", [0])),
        ("local:0,2", ("local", [0, 2])),
        ("local:0,2-3", ("local", [0, 2, 3])),
        ("local:0-2", ("local", [0, 1, 2])),
        (" workstation : 1, 3-4 ", ("workstation", [1, 3, 4])),
        ("local:2,0-2,2", ("local", [0, 1, 2])),
    ],
)
def test_parse_gpu_indices_token_valid(token, expected):
    assert client_module.parse_gpu_indices_token(token) == expected

@pytest.mark.parametrize(
    "token",
    [
        "local",
        "local:",
        ":0,1",
        "local:-1",
        "local:3-1",
        "local:0,,2",
        "local:1.5",
        "local:+1",
        "local:any",
    ],
)
def test_parse_gpu_indices_token_invalid(token):
    with pytest.raises(ValueError):
        client_module.parse_gpu_indices_token(token)

def test_validate_gpu_indices_empty_map_is_noop():
    session = _FakeSession({}, [])
    client_validation.validate_gpu_indices_by_resource(session)
def test_validate_gpu_indices_accepts_implicit_local():
    session = _FakeSession({"local": [0, 2]}, [])
    client_validation.validate_gpu_indices_by_resource(session)
def test_validate_gpu_indices_accepts_direct_resource_subset():
    resource = structures.Resource_direct(
        name="workstation", gpu_indices=[0, 1, 2])
    session = _FakeSession({"workstation": [1, 2]}, [resource])
    client_validation.validate_gpu_indices_by_resource(session)
def test_validate_gpu_indices_rejects_unknown_resource():
    session = _FakeSession({"missing": [0]}, [])
    with pytest.raises(ValueError, match="was not found"):
        client_validation.validate_gpu_indices_by_resource(session)
def test_validate_gpu_indices_rejects_non_direct_resource():
    resource = structures.Resource_remote_slurm(name="delta")
    session = _FakeSession({"delta": [0]}, [resource])
    with pytest.raises(ValueError, match="only valid for Resource_direct"):
        client_validation.validate_gpu_indices_by_resource(session)
def test_validate_gpu_indices_rejects_index_outside_resource_list():
    resource = structures.Resource_direct(
        name="workstation", gpu_indices=[0, 1, 2])
    session = _FakeSession({"workstation": [1, 3]}, [resource])
    with pytest.raises(ValueError, match="not in resource gpu_indices"):
        client_validation.validate_gpu_indices_by_resource(session)

def test_resolve_direct_gpu_indices_intersection():
    assert client_validation.resolve_direct_gpu_indices(
        [0, 1, 2], [1, 2]) == [1, 2]
    assert client_validation.resolve_direct_gpu_indices(
        None, [0, 2]) == [0, 2]
    assert client_validation.resolve_direct_gpu_indices(
        [0, 1], None) == [0, 1]
    assert client_validation.resolve_direct_gpu_indices(None, None) is None