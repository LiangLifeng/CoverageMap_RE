"""Rescue-only synthetic checks; run in same environment as original plan."""
import json
from pathlib import Path

import pytest

from bin import raw_reference_geometry as old
from bin import raw_reference_tail_rescue as rescue
from test_raw_query_vnext import _fixture


def test_reuse_existing_group_and_manual_seal(tmp_path, monkeypatch):
    _fixture(tmp_path)
    original=tmp_path/'original'; original.mkdir()
    target=tmp_path/'rescue'
    plan=tmp_path/'reference-plan'
    c=old.contract('read',0,'primary_only','strict',5)
    old.plan(tmp_path/'reference.sqlite',plan,original,c)
    spec,=plan.glob('group-*.json')
    old.build(spec,original,tmp_path/'old-receipt.json')
    original_manifest=(original/'groups'/spec.stem.removeprefix('group-')/'manifest.json')
    frozen=original_manifest.read_bytes()
    original,target=rescue.roots(original,target)
    result=rescue.prepare(plan,original,target,8,256)
    assert result['original_groups']==1 and result['shards']==0
    def forbidden(*a,**k):
        pytest.fail('Existing group was re-decoded')
    monkeypatch.setattr(rescue,'extract_once',forbidden)
    assert rescue.merge(plan,original,target,tmp_path/'reference.sqlite',tmp_path/'check.json')==0
    assert not (original/'bundle.json').exists()
    assert rescue.merge(plan,original,target,tmp_path/'reference.sqlite',tmp_path/'publish.json',True)==0
    assert original_manifest.read_bytes()==frozen
    old.ReferenceBundle(original,tmp_path/'reference.sqlite',c)


def test_missing_group_resume_and_merge(tmp_path, monkeypatch):
    _fixture(tmp_path)
    original=tmp_path/'original';original.mkdir()
    original,target=rescue.roots(original,tmp_path/'rescue')
    plan=tmp_path/'reference-plan'
    c=old.contract('read',0,'primary_only','strict',5)
    old.plan(tmp_path/'reference.sqlite',plan,original,c)
    result=rescue.prepare(plan,original,target,1,256)
    assert result['pending_groups']==1 and result['shards']==1
    shard=Path(result['taskfile']).read_text().strip()
    assert rescue.run_shard(target,shard)=={'decoded':1}
    def forbidden(*a,**k):
        pytest.fail('Existing source checkpoint was re-decoded')
    monkeypatch.setattr(rescue,'extract_once',forbidden)
    assert rescue.run_shard(target,shard)=={'reused':1}
    assert rescue.merge(plan,original,target,tmp_path/'reference.sqlite',tmp_path/'check.json')==0
    assert rescue.merge(plan,original,target,tmp_path/'reference.sqlite',tmp_path/'publish.json',True)==0
    assert json.loads((tmp_path/'publish.json').read_text())['rescued']==1
    old.ReferenceBundle(original,tmp_path/'reference.sqlite',c)


def test_missing_is_not_sealed(tmp_path):
    _fixture(tmp_path)
    original=tmp_path/'original';original.mkdir()
    original,target=rescue.roots(original,tmp_path/'rescue')
    plan=tmp_path/'reference-plan'
    c=old.contract('read',0,'primary_only','strict',5)
    old.plan(tmp_path/'reference.sqlite',plan,original,c)
    rescue.prepare(plan,original,target,1,256)
    assert rescue.merge(plan,original,target,tmp_path/'reference.sqlite',tmp_path/'check.json',True)==2
    assert not (original/'bundle.json').exists()
