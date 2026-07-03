# ASDKit CLI Quickstart

Use `uv` for all commands.

## Health check

```bash
uv sync
uv run asdkit --help
uv run pytest -q
```

## Create a local run

Runtime outputs belong under gitignored `state/<run>/`.

```bash
RUN=state/demo
uv run asdkit candidates-score --ledger $RUN/ledger
uv run asdkit prompt-baseline --ledger $RUN/ledger
uv run asdkit forecast --candidate-id DMATMS --ledger $RUN/ledger
uv run asdkit sweep --candidate-id DMATMS --ledger $RUN/ledger
uv run asdkit report --ledger $RUN/ledger --output $RUN/report.md
uv run asdkit audit $RUN/report.md --ledger $RUN/ledger
```

After preparing accepted SiO2/SiNx surface records, use the integrated Layer-2 path:

```bash
uv run asdkit screen-inhibitors --surface-record-gs <sio2_hash> --surface-record-ngs <sinx_hash> --ledger $RUN/ledger
uv run asdkit forecast-from-screen <inhibitor_screen_hash> --ledger $RUN/ledger
```

## Inspect records

```bash
uv run asdkit check <record_hash> --ledger $RUN/ledger
uv run asdkit explain <record_hash> --ledger $RUN/ledger
```

Use only `accepted` records for paper/report claims. `suspect` records can guide next checks but must be labelled with their failed checks or evidence gaps.
