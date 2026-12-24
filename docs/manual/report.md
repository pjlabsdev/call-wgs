# Report part and result page

Every run also writes, from `PREFIX.json` and the run log:

- `PREFIX.report.json` (schema `genome.report.v1`): the report part for the overall report of
  Genome: `head`, `findings` with their certainty, `results` (tables and charts as data), `quality`
  with requirement and `ok`, `meaning`, `method`, `validation`, `limits`, `references`. Texts are
  message keys; the messages in German and English (Fluent syntax) are in `messages`. `checksum` is
  the CRC32 of the part as compact JSON without that field.
- `PREFIX.html`: one self-contained page (fonts embedded, no network), German and English, tabs
  "Result" and "Details", light and dark, print on A4 with page numbers. The switches work without
  JavaScript. The first language comes from `CALL_WGS_LANG` (`de` or `en`) or `LANG`.

Both can be built again from an existing result:

```
call-wgs report PREFIX.json [--text de|en]   # --text prints the part as plain text
call-wgs html PREFIX.json                    # page and report part
```

Run quality: mean depth of the autosomes at least 25x; for a whole genome Ts/Tv of 1.9 to 2.2; sex
chromosomes clearly XX or XY. For `sv`: mean depth and fragment length; for `cnv`: reads per bin and
noise. A value without a check mark is shown for information.
