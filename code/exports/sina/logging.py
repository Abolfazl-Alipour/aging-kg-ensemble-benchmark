"""Structured logging (stdlib only).

Public-repo adaptation of the original structlog setup: same
``configure_logging`` / ``get_logger`` API and the same
``log.info("event", key=value)`` call style, rendered as one JSON object
per line on stdout, without the structlog dependency.
"""

import json
import logging
import sys
from datetime import datetime, timezone
from pathlib import Path


class _EventLogger:
    """Bound logger accepting structlog-style ``(event, **fields)`` calls."""

    def __init__(self, name: str) -> None:
        self._logger = logging.getLogger(name)
        self._name = name

    def _emit(self, level: int, event: str, fields: dict) -> None:
        if not self._logger.isEnabledFor(level):
            return
        record = {
            "event": event,
            "level": logging.getLevelName(level).lower(),
            "logger": self._name,
            "timestamp": datetime.now(timezone.utc).isoformat(),
            **fields,
        }
        self._logger.log(level, "%s", json.dumps(record, default=str))

    def debug(self, event: str, **fields) -> None:
        self._emit(logging.DEBUG, event, fields)

    def info(self, event: str, **fields) -> None:
        self._emit(logging.INFO, event, fields)

    def warning(self, event: str, **fields) -> None:
        self._emit(logging.WARNING, event, fields)

    def error(self, event: str, **fields) -> None:
        self._emit(logging.ERROR, event, fields)


def configure_logging(log_file: Path | None = None, level: str = "INFO") -> None:
    """Configure JSON-line logging to stdout and optionally a file."""
    handlers: list[logging.Handler] = [logging.StreamHandler(sys.stdout)]
    if log_file is not None:
        log_file = Path(log_file)
        log_file.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file, encoding="utf-8"))
    logging.basicConfig(
        format="%(message)s",
        level=getattr(logging, level.upper(), logging.INFO),
        handlers=handlers,
        force=True,
    )


def get_logger(name: str) -> _EventLogger:
    return _EventLogger(name)
