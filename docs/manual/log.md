# Run log

Every run writes `PREFIX.log.jsonl` (one JSON object per line, schema `genome.log.v1`) and
`PREFIX.log.txt` (the same events for people), line by line at once, so the log of an interrupted
run is readable. The log names files without their folders and holds no reads, variants or
genotypes.

Every event has `schema`, `seq` (from 1), `t` (seconds since the start) and `kind`:

| Kind | Further fields |
|---|---|
| `header` | `tool`, `version`, `commit`, `platform`, `mode` (bam, cram), `command`, `parameters`, `environment_set` (every `CALLWGS_*` variable set), `defaults`, `inputs` (`name`, `bytes`, `crc32`, `crc32_scope`), `reference` |
| `begin` | `step` |
| `end` | `step`, `seconds`, `peak_mb` (Linux only, else null), `counts` |
| `progress` | `step`, `done`, `total`, `unit` (`bases`), `eta_s`; at most every 2 seconds |
| `decision` | `step`, `subject`, `decision`, `reason`, `values` |
| `error` | `code`, `message`, `what`, `cause`, `fix` ([error codes](errors.md)) |
| `end_run` | `ok`, `seconds`, `peak_mb`, `outputs`; last line of a finished run |

Steps: `call` (counts `bases`, `reads`, `records` = `pass` + `filtered`) and `write` (`files`).

`call-wgs sv` has the step `sv` (counts `bases`, `reads`, `breakpoints`, `candidates`, `records` =
`pass` + `filtered`) and decides on `library` (length of the fragments); `call-wgs cnv` has `depth`
(`bases`, `reads`) and `segments` (`segments` = `pass` + `filtered`) and decides on `copies of X and
Y` and `noise`.

Decisions: `reference` (genome build by the length of chromosome 1), `sample` (where the name comes
from), `filter NAME` (records rejected by each filter), `sex` (XX, XY, unclear or not_determined,
with the two depth ratios).

A run without `end_run` was interrupted; a failed run ends with `error`.
