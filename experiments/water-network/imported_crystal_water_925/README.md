# imported_crystal_water_925

Scaffolded by `python -m claimcheck.scaffold` from crystal_water_fingerprint_canon494.csv, crystal_water_fingerprint_canon925.csv, crystal_water_fingerprint_legacy494.csv, crystal_water_fingerprint_legacy925.csv, crystal_water_sites_canon494.csv, crystal_water_sites_canon925.csv —
24520 row(s), 104 column(s), 88 numeric.

```bash
snakemake -n                      # always first: read the job list
snakemake -c1                     # check the claims, describe the data
python -m claimcheck.grading .    # which of those files may be quoted, and why not
```

## What is true in here already

Read from the data: the row and value counts, the inferred column types, and the
sha256 of every file under `data/`. That digest is checked on every load, so
replacing a file without saying so stops the run instead of changing an answer.

## What is missing, on purpose

1. **The units.** Every numeric column is declared with no `unit`, and a comment
   saying so. `claimcheck` does not guess: a relationship touching an undeclared
   column comes back `unverifiable`, which is **not a pass**. Declaring a unit is
   a judgement about what was measured, and a scaffolder that made it would be
   inventing the fact you are here to record.

2. **The claims.** `context.toml` ends with a commented `[[relationships]]`
   template naming real columns from your data. A relationship needs `claimed` —
   the number somebody asserted — and nothing in a CSV says what anyone claimed.
   Uncomment it, put your own number in, and run `snakemake -c1` again.

Until you do (2) the workflow runs and checks nothing, which is honest: zero
claims checked, and it says so.

## What each file is for

    context.toml   what the columns mean, and what is claimed about them
    Snakefile      the recipe. Snakemake records the digests, code and times
    data/          the data, copied in so the project is self-contained
    results/       written by the workflow: claims.json, croissant.json
