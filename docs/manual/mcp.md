# MCP server

`call-wgs mcp` is a Model Context Protocol server over standard input and output (JSON-RPC 2.0, one
message per line). It works only on this computer: it starts call-wgs as a child process and reads
files; nothing goes over the network. The only action that stops something is `run_cancel`.

```json
{"mcpServers": {"call-wgs": {"command": "/path/to/call-wgs", "args": ["mcp"]}}}
```

## run_start

Starts a run: `command` (`call`, the default, [`sv`](sv.md) or [`cnv`](cnv.md)), `input` (BAM or CRAM), `reference`, `prefix`, optional `threads`, `regions`, `sample`.
Every command needs its own
`prefix`, since the file names are the same. Returns `run_id`, `prefix` and the log path.

## run_status

State (running, finished, failed, cancelled; for a prefix without run_id: finished, failed, running
or interrupted), last step, last progress event with time left, error and end event.

## run_cancel

Stops a run this server started. Partial files stay; the log ends without `end_run`.

## result_read

PREFIX.json; with `contig` only the counts of that chromosome.

## variants_read

VCF records of a `region` (chr20:1000000-1010000) through the index, at most `limit` (default 100);
`matched` counts all.

## log_read

Events of PREFIX.log.jsonl filtered by `kind`, `step`, `contains` and `after_seq`, at most `limit`
(default 200, the last ones).

## explain

The decisions about one `subject` (`reference`, `sample`, `sex`, `filter ML`, ...) with reason and
values, and the errors of the run.

## version

Version and commit, the schemas, and the default settings.

## Resources

The manual pages (`call-wgs://manual/NAME`) and the result and log files of the runs started by this
server (`file://`).
