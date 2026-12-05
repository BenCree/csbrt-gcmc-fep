# Declared versus measured file sizes across the GCMC literature manifest

- **System**: All `83` documents declared in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/literature/literature_manifest.tsv` (`46` PDFs, `29` Markdown files, `8` LaTeX/PDF reports).
- **One point**: One documented artifact plotting manifest-declared byte size against on-disk `stat().st_size`, scaled to `10^6` bytes.
- **Blue circles (`PDF literature`)**: Archived PDF papers (`n = 46`).
- **Orange squares (`Markdown docs`)**: Shared and project Markdown literature notes (`n = 29`).
- **Green triangles (`Report TeX/PDF`)**: Project technical report sources and compiled PDFs (`n = 8`).
- **Dashed grey line (`y = x`)**: Identity reference where declared byte count equals measured on-disk byte count (Spearman rho = 1.0 across all 83 documents; no error bars because byte sizes are exact deterministic counts).
