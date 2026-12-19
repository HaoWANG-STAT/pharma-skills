# Group sequential survival designs

Install the whole directory, including `examples/` and `scripts/lib/`. Use [SKILL.md](SKILL.md) to choose a script, copy it out and change the parameter block. Never edit the installed copy. For instance, from the repository root:

```sh
cp group-sequential-design/examples/lock.R my_lock.R
# Edit my_lock.R, then run:
Rscript --vanilla my_lock.R group-sequential-design
```

Unmodified examples also run directly via `Rscript --vanilla group-sequential-design/examples/lock.R`. The last stdout line is JSON. A failed check exits nonzero. The underlying `scripts/gsd_ahr.R` and `scripts/gsd_recalc.R` commands also accept comma-separated vectors (see their headers). Examples are analytical aids, not substitutes for protocol review or verification. In particular, the equal-design multiplicity simulation evaluates candidate local levels at a supplied correlation, not arbitrary adaptive platforms or strong error control by itself.

Run `python group-sequential-design/tests/lint_docs.py` and `Rscript --vanilla group-sequential-design/tests/check_anchors.R` to check the installation.

[MIT](LICENSE)
