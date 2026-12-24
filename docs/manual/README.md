# call-wgs manual

call-wgs finds SNVs and small indels, structural variants and copy numbers in whole-genome short
reads (BAM or CRAM), with one command for each. Research use only.

| Page | Content |
|---|---|
| [call](call.md) | command line, inputs, written files, exit codes, `faidx` |
| [sv](sv.md) | `call-wgs sv`: structural variants of 50 bases or more |
| [cnv](cnv.md) | `call-wgs cnv`: copy numbers from the read depth |
| [method](method.md) | how SNVs and small indels are found |
| [output](output.md) | the VCF and PREFIX.json of `call` (schema genome.call.v1) |
| [report](report.md) | PREFIX.report.json (genome.report.v1) and the page PREFIX.html |
| [log](log.md) | run log PREFIX.log.jsonl / .log.txt (schema genome.log.v1) |
| [mcp](mcp.md) | MCP server for agents (`call-wgs mcp`) |
| [diag](diag.md) | diagnostic package (`call-wgs diag`) |
| [switches](switches.md) | environment variables |
| [errors](errors.md) | error codes |
| [validate](validate.md) | `call-wgs-validate`: truth, accuracy, model training |
