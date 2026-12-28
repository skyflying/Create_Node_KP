"""File, column and sheet names that stay unique and keep non-Latin text."""
import re

_RESERVED = {"con", "prn", "aux", "nul"} | {f"{p}{i}" for p in ("com", "lpt") for i in range(1, 10)}


def safe_filename(name, max_bytes=120):
    """Replace only what file systems reject; Chinese and other scripts are kept."""
    text = re.sub(r'[\\/:*?"<>|\x00-\x1f\x7f]+', "_", str(name))
    text = truncate_utf8(re.sub(r"\s+", " ", text).strip(" ."), max_bytes).strip(" .")
    if not text:
        text = "group"
    if text.split(".")[0].lower() in _RESERVED:
        text = "_" + text
    return text


def truncate_utf8(text, max_bytes):
    raw = str(text).encode("utf-8")
    return str(text) if len(raw) <= max_bytes else raw[:max_bytes].decode("utf-8", "ignore")


class UniqueNames:
    """Hands out names that never collide, ignoring case (as Windows and SQLite do)."""

    def __init__(self, reserved=()):
        self._used = {r.casefold() for r in reserved}

    def take(self, wanted, max_bytes=None, max_chars=None):
        n, candidate = 1, None
        while candidate is None or candidate.casefold() in self._used:
            suffix = "" if n == 1 else f"_{n}"
            base = str(wanted)
            if max_bytes:
                base = truncate_utf8(base, max_bytes - len(suffix))
            if max_chars:
                base = base[:max_chars - len(suffix)]
            base = base.rstrip() or "_"
            candidate = base + suffix
            n += 1
        self._used.add(candidate.casefold())
        return candidate
