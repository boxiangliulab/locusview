"""Tests for the News page (routers/news.py)."""

from __future__ import annotations

from fastapi.testclient import TestClient

from locusview.requestinfo import FakeQtlRepository
from locusview.web import create_app

# News never touches the repository, but pass one explicitly anyway — a bare
# create_app() falls back to _default_repository(), which reads real DB settings
# from .env if present (non-hermetic).
client = TestClient(create_app(repository=FakeQtlRepository()))


def test_news_renders_entries() -> None:
    response = client.get("/news")
    assert response.status_code == 200
    assert "News" in response.text
    assert "Search data links to LocusZoom plots" in response.text
    assert "Browse tissues and the expanded QTL catalogue" in response.text
    for title in ("Contribute your own GWAS and QTL data",
                  "Variant annotation and gene constraint",
                  "Explore: seven ways to view the data"):
        assert title in response.text


def test_news_has_no_stale_upcoming_body_map() -> None:
    response = client.get("/news")
    assert 'class="news-entry upcoming"' not in response.text
    assert "Upcoming" not in response.text


def test_news_nav_marks_news_active() -> None:
    response = client.get("/news")
    assert 'href="/news" class="active"' in " ".join(response.text.split())


def test_news_points_contributors_to_the_contribute_page() -> None:
    text = " ".join(client.get("/news").text.split())
    assert '<a href="/contribute">Contribute</a>' in text
    assert "planned for a later phase" not in text
    assert "data@locusview.org" not in text
