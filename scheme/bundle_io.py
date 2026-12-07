"""Serialize JSON and TSV members shared by both evaluation bundles."""

import csv
import io
import json
from collections.abc import Iterable
from dataclasses import asdict, fields

UNAVAILABLE_TSV_VALUE = "unavailable"


def json_bytes(value: object) -> bytes:
    """Serialize one human-readable JSON artifact with a terminal newline."""
    return (
        json.dumps(value, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    ).encode("utf-8")


def _tsv_value(value: object) -> object:
    if value is None:
        return UNAVAILABLE_TSV_VALUE
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, tuple | list | dict):
        return json.dumps(value, separators=(",", ":"), ensure_ascii=False)
    return value


def dataclass_rows_to_tsv(row_type: type[object], rows: Iterable[object]) -> bytes:
    """Serialize dataclass rows as a rectangular UTF-8 TSV table."""
    field_names = tuple(field.name for field in fields(row_type))
    output = io.StringIO(newline="")
    writer = csv.DictWriter(
        output,
        fieldnames=field_names,
        dialect="excel-tab",
        lineterminator="\n",
        extrasaction="raise",
    )
    writer.writeheader()
    for row in rows:
        row_data = asdict(row)
        writer.writerow(
            {
                field_name: _tsv_value(row_data[field_name])
                for field_name in field_names
            }
        )
    return output.getvalue().encode("utf-8")
