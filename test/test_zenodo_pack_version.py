"""zenodo_pack.release_version: the record's version is the release the tag names."""
from pharmacolib.export.zenodo_pack import release_version


def test_release_version_from_the_tag():
    assert release_version({"git_tag": "v26.11-rc20", "snapshot_date": "2026-12-01"}) == "26.11"
    assert release_version({"git_tag": "v26.11", "snapshot_date": "2026-12-01"}) == "26.11"
    assert release_version({"git_tag": "v26.11.1", "snapshot_date": "2026-12-01"}) == "26.11.1"


def test_release_version_falls_back_to_the_snapshot_date():
    assert release_version({"git_tag": None, "snapshot_date": "2026-12-01"}) == "2026-12-01"
    assert release_version({"git_tag": "nightly", "created": "2026-12-01T07:00:00+00:00"}) == "2026-12-01"
