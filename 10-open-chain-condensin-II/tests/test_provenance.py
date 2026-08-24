from __future__ import annotations

import json

import pytest

from condensin_ii.provenance import (
    artifact_manifest,
    atomic_write_text,
    config_sha256,
    create_run_directory,
    environment_spec_hashes,
    sha256_file,
    installed_polychrom_source,
    snapshot_source_tree,
    source_tree_manifest,
)


def test_atomic_write_and_hash(tmp_path):
    path = atomic_write_text(tmp_path / "nested" / "value.txt", "hello\n")
    assert path.read_text() == "hello\n"
    assert len(sha256_file(path)) == 64
    atomic_write_text(path, "replacement\n")
    assert path.read_text() == "replacement\n"


def test_run_directory_refuses_nonempty_overwrite(tmp_path):
    run = create_run_directory(tmp_path / "run")
    (run / "data").write_text("x")
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        create_run_directory(run)


def test_manifest_uses_relative_paths_and_excludes_itself(tmp_path):
    atomic_write_text(tmp_path / "a.txt", "a")
    atomic_write_text(tmp_path / "nested" / "b.txt", "bb")
    atomic_write_text(tmp_path / "manifest.json", "{}")
    manifest = artifact_manifest(tmp_path)
    assert set(manifest["files"]) == {"a.txt", "nested/b.txt"}
    assert manifest["files"]["nested/b.txt"]["bytes"] == 2


def test_config_hash_is_canonical():
    assert config_sha256({"b": 2, "a": 1}) == config_sha256({"a": 1, "b": 2})
    assert json.loads('{"a": 1}') == {"a": 1}


def test_environment_specs_are_hashed_without_absolute_paths(tmp_path):
    (tmp_path / "environment.yml").write_text("name: test\n")
    (tmp_path / "environment.lock.yml").write_text("name: locked\n")
    records = environment_spec_hashes(tmp_path)
    assert set(records) == {"environment.yml", "environment.lock.yml"}
    assert all(record["available"] for record in records.values())
    assert all(len(record["sha256"]) == 64 for record in records.values())
    assert str(tmp_path) not in json.dumps(records)


def test_installed_polychrom_source_records_exact_pep610_commit(monkeypatch):
    commit = "1e9ac0f7955c1158b86c98367869ffabe2a04938"

    class Distribution:
        @staticmethod
        def read_text(name):
            assert name == "direct_url.json"
            return json.dumps(
                {
                    "url": "https://github.com/open2c/polychrom.git",
                    "vcs_info": {
                        "vcs": "git",
                        "commit_id": commit,
                        "requested_revision": commit,
                    },
                }
            )

    monkeypatch.setattr("importlib.metadata.distribution", lambda name: Distribution())
    source = installed_polychrom_source()
    assert source["exact_commit"] is True
    assert source["commit_id"] == commit
    assert source["requested_revision"] == commit
    assert source["direct_url"]["url"].endswith("polychrom.git")


def test_polychrom_branch_request_is_not_an_exact_commit(monkeypatch):
    class Distribution:
        @staticmethod
        def read_text(name):
            return json.dumps(
                {
                    "url": "https://example.invalid/polychrom.git",
                    "vcs_info": {
                        "commit_id": "1" * 40,
                        "requested_revision": "master",
                    },
                }
            )

    monkeypatch.setattr("importlib.metadata.distribution", lambda name: Distribution())
    assert installed_polychrom_source()["exact_commit"] is False


def test_source_snapshot_copies_and_hashes_executable_tree(tmp_path):
    (tmp_path / "src/pkg").mkdir(parents=True)
    (tmp_path / "src/pkg/module.py").write_text("VALUE = 1\n")
    (tmp_path / "pyproject.toml").write_text("[project]\nname='x'\n")
    (tmp_path / "environment.yml").write_text("name: x\n")
    (tmp_path / "environment.lock.yml").write_text("name: x-lock\n")

    expected = source_tree_manifest(tmp_path)
    actual = snapshot_source_tree(tmp_path, tmp_path / "run/source_snapshot")
    assert actual == expected
    assert actual["file_count"] == 4
    copied = tmp_path / "run/source_snapshot/src/pkg/module.py"
    assert copied.read_text() == "VALUE = 1\n"
    stored = json.loads(
        (tmp_path / "run/source_snapshot/source_manifest.json").read_text()
    )
    assert stored["tree_sha256"] == expected["tree_sha256"]
