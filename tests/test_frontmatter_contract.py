"""Submission-contract checks for the PLOS front matter."""

from __future__ import annotations

import re
from pathlib import Path


SOURCE = (
    Path(__file__).resolve().parents[1]
    / "manuscript"
    / "manuscript_plos_source.md"
)


def _section(name: str) -> str:
    text = SOURCE.read_text(encoding="utf-8")
    match = re.search(
        rf"^# {re.escape(name)}\s*$\n+(.*?)(?=^# )",
        text,
        flags=re.MULTILINE | re.DOTALL,
    )
    assert match is not None, f"Missing section: {name}"
    return " ".join(match.group(1).split())


def _word_count(text: str) -> int:
    return len(re.findall(r"\b[\w]+(?:[–—'-][\w]+)*\b", text, re.UNICODE))


def test_plos_frontmatter_contract() -> None:
    abstract = _section("Abstract")
    author_summary = _section("Author Summary")
    abstract_words = _word_count(abstract)
    author_summary_words = _word_count(author_summary)

    print(
        f"Abstract: {abstract_words} words; "
        f"Author Summary: {author_summary_words} words"
    )

    assert abstract_words <= 300
    assert 150 <= author_summary_words <= 200
    assert not re.search(r"\[\d+(?:[,\-–]\d+)*\]", abstract)
    assert re.search(r"\b(?:we|our)\b", author_summary, re.IGNORECASE)
