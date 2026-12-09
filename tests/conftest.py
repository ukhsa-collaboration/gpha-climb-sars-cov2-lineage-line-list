from pathlib import Path

import pytest

from covid_linelist import linelist_utilities as ull

TEST_DATA_PATH = Path(__file__).resolve().parent / "test_data"
ALIAS_SNAPSHOT = TEST_DATA_PATH / "pango_alias_key.json"


class _FakeResponse:
    """Stands in for requests.Response; get_pango_aliases only reads .text."""

    def __init__(self, text):
        self.text = text

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


@pytest.fixture
def pango_dict(monkeypatch):
    """Filtered alias dict from the committed snapshot, via the real get_pango_aliases()."""
    snapshot = ALIAS_SNAPSHOT.read_text()
    monkeypatch.setattr(ull.requests, "get", lambda url: _FakeResponse(snapshot))
    return ull.get_pango_aliases()
