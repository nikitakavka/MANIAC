from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Iterable

from pydantic import BaseModel

from asdkit.core.schemas import CalcRecord, RecordStatus


def canonical_data(obj: Any) -> Any:
    if isinstance(obj, BaseModel):
        return obj.model_dump(mode="json", exclude_none=True)
    if isinstance(obj, dict):
        return {str(k): canonical_data(v) for k, v in sorted(obj.items(), key=lambda kv: str(kv[0]))}
    if isinstance(obj, (list, tuple)):
        return [canonical_data(v) for v in obj]
    return obj


def canonical_json(obj: Any) -> str:
    return json.dumps(canonical_data(obj), sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def sha256_json(obj: Any) -> str:
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def record_hash(record: CalcRecord) -> str:
    payload = record.model_dump(mode="json", exclude={"id", "created_at"}, exclude_none=True)
    return sha256_json(payload)


class Ledger:
    """Content-addressed append-only JSON ledger for reportable calculations."""

    def __init__(self, root: str | Path = "state/ledger") -> None:
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def path_for(self, record_id: str) -> Path:
        if not record_id or "/" in record_id:
            raise ValueError("invalid record id")
        return self.root / f"{record_id}.json"

    def put(self, record: CalcRecord) -> tuple[CalcRecord, bool]:
        rid = record.id or record_hash(record)
        normalized = record.model_copy(update={"id": rid})
        path = self.path_for(rid)
        if path.exists():
            existing = CalcRecord.model_validate_json(path.read_text())
            if record_hash(existing) == record_hash(normalized):
                return existing, False
            raise FileExistsError(f"refusing to overwrite ledger record {rid}")
        path.write_text(normalized.model_dump_json(indent=2), encoding="utf-8")
        return normalized, True

    def get(self, record_id: str) -> CalcRecord:
        return CalcRecord.model_validate_json(self.path_for(record_id).read_text())

    def query(
        self,
        *,
        kind: str | None = None,
        status: RecordStatus | str | None = None,
        include_rejected: bool = False,
    ) -> list[CalcRecord]:
        out: list[CalcRecord] = []
        for path in sorted(self.root.glob("*.json")):
            rec = CalcRecord.model_validate_json(path.read_text())
            if not include_rejected and rec.status == RecordStatus.rejected:
                continue
            if kind is not None and rec.kind != kind:
                continue
            if status is not None and rec.status != status:
                continue
            out.append(rec)
        return out

    def contains(self, record_or_id: CalcRecord | str) -> bool:
        rid = record_or_id if isinstance(record_or_id, str) else (record_or_id.id or record_hash(record_or_id))
        return self.path_for(rid).exists()


def put_many(ledger: Ledger, records: Iterable[CalcRecord]) -> list[CalcRecord]:
    stored = []
    for record in records:
        stored.append(ledger.put(record)[0])
    return stored
