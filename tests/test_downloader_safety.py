"""Offline checks for the optional downloader's preview and integrity guarantees."""

import gzip
import hashlib
from pathlib import Path
import sys
from unittest.mock import Mock

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "download_development"))
import download_igvf as downloader


@pytest.fixture
def transfers(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    payload = b"test file contents\n"
    digest = hashlib.md5(payload).hexdigest()
    Path("input.tsv").write_text(
        "R1_path\tR2_path\tR1_md5sum\tR2_md5sum\n"
        f"IGVFFITEST\t\t{digest}\t\n"
    )
    get = Mock()
    get.return_value.headers = {}
    get.return_value.iter_content.return_value = [gzip.compress(payload)]
    auth = Mock()
    upload = Mock(side_effect=lambda path, args: f"gs://test/files/{Path(path).name}")
    monkeypatch.setattr(downloader.requests, "get", get)
    monkeypatch.setattr(downloader, "get_auth", auth)
    monkeypatch.setattr(downloader, "upload_to_gcs", upload)
    args = ["--sample", "input.tsv", "--gcs-upload", "--gcs-bucket", "test", "--gcs-prefix", "files"]
    return args, get, auth, upload


def test_dry_run_never_writes_or_contacts_remote_services(transfers, capsys):
    args, get, auth, upload = transfers
    existing = Path("updated_paths_input.tsv")
    existing.write_text("keep me")
    downloader.main(args + ["--dry-run", "--gcs-force-upload"])
    assert "Would upload updated_paths_input.tsv" in capsys.readouterr().out
    assert existing.read_text() == "keep me"
    assert not Path("downloads").exists()
    auth.assert_not_called()
    get.assert_not_called()
    upload.assert_not_called()


@pytest.mark.parametrize("flags", [[], ["--gunzip"]])
def test_checksum_mismatch_stops_before_file_or_sheet_upload(transfers, flags):
    args, get, _, upload = transfers
    get.return_value.iter_content.return_value = [gzip.compress(b"different contents")]
    with pytest.raises(ValueError, match="Checksum mismatch"):
        downloader.main(args + flags)
    upload.assert_not_called()
    assert not Path("updated_paths_input.tsv").exists()


@pytest.mark.parametrize("flags", [[], ["--gunzip"]])
def test_content_checksum_matches_both_new_and_cached_files(transfers, flags):
    args, get, _, upload = transfers
    downloader.main(args + flags)
    downloader.main(args + flags)
    get.assert_called_once()
    assert upload.call_count == 4
    assert "gs://test/files/IGVFFITEST.fastq" in Path("updated_paths_input.tsv").read_text()


def test_failed_transfer_does_not_publish_a_partial_sheet(transfers):
    args, _, _, upload = transfers
    upload.side_effect = None
    upload.return_value = None
    with pytest.raises(OSError, match="Transfer failed"):
        downloader.main(args)
    upload.assert_called_once()
    assert not Path("updated_paths_input.tsv").exists()


def test_dry_run_only_accepts_local_input(transfers, monkeypatch):
    args, _, _, _ = transfers
    read = Mock()
    monkeypatch.setattr(downloader.pd, "read_csv", read)
    args[1] = "https://example.invalid/input.tsv"
    with pytest.raises(FileNotFoundError):
        downloader.main(args + ["--dry-run"])
    read.assert_not_called()


def test_sheet_upload_failure_is_reported_as_an_error(transfers):
    args, _, _, upload = transfers
    upload.side_effect = ["gs://test/files/IGVFFITEST.fastq.gz", None]
    with pytest.raises(OSError, match="Sample sheet upload"):
        downloader.main(args)
    assert upload.call_count == 2
