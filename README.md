# FederatedGEE-p#2

Paper 2 of the series derived from the book *Federated Analytics and Learning in
Biomedical and Health Care Sciences with R* (Springer): generalised estimating
equations (GEE) fitted across sites that do not share participant-level data.

Status: first complete draft, 8 December 2026. Every number in the text comes
from `results/`, which the three code files write; the points still open are
listed at the end.

## Contents

| Path | Content |
|---|---|
| `paper/manuscript.md` | the manuscript (Pandoc Markdown, citations as `[@key]`) |
| `paper/references.bib` | the bibliography; every DOI resolved on 8 December 2026 |
| `paper/reference-check.md` | how each cited source was checked, and what the authors still need to read |
| `code/01_federated_gee.Rmd` | the functions (site side, coordinator, two-stage comparator) and their numerical checks |
| `code/02_simulation.Rmd` | the two simulation studies, Tables 2 and 3, Figures 1 and 2 |
| `code/03_application_tereco.Rmd` | the TERECO application, Tables 4 and 5 |
| `code/*.html` | the three files as rendered for this draft |
| `results/` | everything the code writes: tables (`.csv`), figures (`.png`), simulation replicates (`.rds`) |
| `data/` | the TERECO file and its dictionary (not tracked by git; see `data/README.md`) |

## How to run

R (4.5 was used) with the packages `geepack`, `geeM`, `ggplot2`, `patchwork`,
`digest`, `knitr` and `rmarkdown`; `geesmv` is optional (one external check in
file 1 is skipped without it).

```r
setwd("code")
rmarkdown::render("01_federated_gee.Rmd")          # about one minute
rmarkdown::render("02_simulation.Rmd")             # reads results/sim_study_*.rds
rmarkdown::render("03_application_tereco.Rmd")     # a few seconds
```

File 2 reads the stored replicates. To run the simulations again (about 20
minutes on two cores):

```r
rmarkdown::render("02_simulation.Rmd",
                  params = list(rerun = TRUE, n_rep = 2000, cores = 2))
```

Each replicate sets its own seed, so the results do not depend on the number of
cores. Files 2 and 3 read the function chunks of file 1 and source them; the
chunks of file 1 marked `purl = FALSE` are its numerical checks.

The manuscript is rendered with Pandoc, for example

```sh
cd paper
pandoc manuscript.md --citeproc -o manuscript.docx
```

## Open points for the authors

1. **Prior art.** A federated GEE was published by Jones, Sheehan, Gaye,
   Laflamme and Burton (*Stat* 2013;2:72-85, doi:10.1002/sta4.19) and
   implemented as `ds.gee` in the early DataSHIELD packages. The paper has been
   read in full and the manuscript credits it for the method, its assumption
   and its remarks on disclosure. The contributions claimed here are the
   bias-corrected sandwich estimators from site messages, the case of a site as
   a cluster, the examination of what the messages disclose at small sites and
   the comparison with two-stage pooling; none of them is in that paper. What
   is said of `ds.gee` still rests on its source as shown by rdrr.io and should
   be checked against the repositories (`paper/reference-check.md`, point 2).
2. **References.** Every DOI resolves to the paper cited, but most papers were
   not opened for this draft. `paper/reference-check.md` says how each source
   was read and which sentences rest on a record or an abstract only.
3. **The book.** Chapter 6 of the book (Sections 6.1 and 6.2) says that no
   federated GEE was found. Point 1 contradicts it; the book has not been
   changed.
4. Co-authors, acknowledgements, funding, conflicts of interest and the
   declaration on the use of AI-assisted tools are placeholders.
5. Target journal and its format (length, reference style, abstract limit; the
   abstract has about 250 words) are not fixed. The draft follows the layout of
   a methods article, with UK spelling.
6. The federation is emulated on one machine. A server-side implementation
   (for example a DataSHIELD package wrapping the site functions of file 1) is
   not part of this draft.
7. Nothing has been committed to git.
