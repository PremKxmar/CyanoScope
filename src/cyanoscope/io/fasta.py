"""Streaming FASTA reader/writer.

Deliberately dependency-free and iterator-based: the genomes this project targets
are 2-7 Mbp, and the whole point is to never hold more of them in memory than the
analysis actually needs.
"""

from __future__ import annotations

import gzip
import io
import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import IO

_WHITESPACE = re.compile(r"\s+")


@dataclass(slots=True)
class Record:
    """A single FASTA record."""

    id: str
    description: str
    seq: str

    @property
    def header(self) -> str:
        return f"{self.id} {self.description}".strip()

    def __len__(self) -> int:
        return len(self.seq)

    def slice(self, start: int, end: int) -> Record:
        """Sub-record over ``[start, end)``, with coordinates recorded in the id."""
        return Record(
            id=f"{self.id}:{start + 1}-{end}", description=self.description, seq=self.seq[start:end]
        )


def _open_text(path: str | Path) -> IO[str]:
    p = Path(path)
    if p.suffix == ".gz":
        return gzip.open(p, "rt")
    return p.open("r")


def parse(source: str | Path | IO[str], *, upper: bool = True) -> Iterator[Record]:
    """Yield :class:`Record` objects from a path, open handle, or raw FASTA text.

    Sequence lines are concatenated with all internal whitespace stripped, so
    wrapped and unwrapped files behave identically.

    >>> list(parse(">a desc\\nACGT\\nACGT\\n"))[0].seq
    'ACGTACGT'
    """
    handle: IO[str]
    close = False
    if isinstance(source, (str, Path)) and "\n" in str(source):
        handle = io.StringIO(str(source))
    elif isinstance(source, (str, Path)):
        handle = _open_text(source)
        close = True
    else:
        handle = source

    try:
        header: str | None = None
        chunks: list[str] = []
        for line in handle:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith(">"):
                if header is not None:
                    yield _make(header, chunks, upper)
                header = line[1:].strip()
                chunks = []
            elif line and not line.startswith(";"):
                chunks.append(line)
        if header is not None:
            yield _make(header, chunks, upper)
    finally:
        if close:
            handle.close()


def _make(header: str, chunks: list[str], upper: bool) -> Record:
    seq = _WHITESPACE.sub("", "".join(chunks))
    if upper:
        seq = seq.upper()
    ident, _, desc = header.partition(" ")
    return Record(id=ident, description=desc.strip(), seq=seq)


def read(
    source: str | Path | IO[str], *, limit: int | None = None, max_length: int | None = None
) -> list[Record]:
    """Read records eagerly.

    :param limit: stop after this many records.
    :param max_length: truncate each sequence to this many bases. Useful for
        interactive requests against whole genomes, where the caller genuinely
        wants a prefix rather than an out-of-memory error.
    """
    out: list[Record] = []
    for rec in parse(source):
        if max_length is not None:
            rec.seq = rec.seq[:max_length]
        out.append(rec)
        if limit is not None and len(out) >= limit:
            break
    return out


def write(records: Iterable[Record], handle: IO[str], *, width: int = 60) -> None:
    """Write records as wrapped FASTA."""
    for rec in records:
        handle.write(f">{rec.header}\n")
        seq = rec.seq
        for i in range(0, len(seq), width):
            handle.write(seq[i : i + width] + "\n")


def to_string(records: Iterable[Record], *, width: int = 60) -> str:
    buf = io.StringIO()
    write(records, buf, width=width)
    return buf.getvalue()


def guess_format(text: str) -> bool:
    """True if ``text`` looks like FASTA (used to give a clear API error otherwise)."""
    stripped = text.lstrip()
    return stripped.startswith(">")
