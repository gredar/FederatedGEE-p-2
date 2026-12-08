# Reference check

Status of the bibliography of `manuscript.md` on 8 December 2026. This file is a
working note for the authors and is not part of the submission.

## What was verified for every entry

Each DOI in `references.bib` was resolved (Crossref, or the registration agency
for the arXiv, Dryad and CRAN DOIs) and the returned title, first author and
year were compared with the entry. No DOI failed, and Crossref marks none of the
papers as retracted. For the arXiv, Dryad and CRAN DOIs only the existence of
the record could be checked. The two entries without a DOI (`sw_dsgee`,
`rctbench2026`) point to web pages consulted on the date given in the entry.

Resolving a DOI shows that the reference exists and is correctly described. It
does not show that the paper says what the manuscript attributes to it. The
table below records, for each entry, how far the source itself was read while
the draft was prepared.

## How each source was read

- **Text**: the full text was read through a fetch tool's account of the open
  full-text page (not the PDF itself); exact figures taken from it should be
  compared with the paper.
- **Abstract**: the PubMed abstract only.
- **Record**: bibliographic record only; the text was not opened for this draft.
  The entry and the sentence that cites it were carried over from the
  bibliography of the book or written from general knowledge of the paper.
- **Code**: source code or package documentation, read through a fetch tool's
  account of the public pages.

| Key | Source | Read | What the manuscript takes from it |
|:--|:--|:--|:--|
| `jones2013` | Jones et al., *Stat* 2013 | **Record — paywalled, no open copy (OpenAlex)** | That GEE can be fitted in DataSHIELD without pooling; the positioning of the whole paper (Sections 1, 2.3, 2.4, 6) |
| `sw_dsgee` | `ds.gee`, `alphaPhiDS`, `scoreVectDS`, `geehelper2` | Code | What the earlier implementation returns (score, information, sum of outer products), that it gives the uncorrected sandwich, builds explicit working correlation matrices and has no disclosure check in the server function (Sections 1, 2.4, 3, 6) |
| `sw_dsbase` | dsBase reference manuals 5.0.0 and 6.3.5 | Code | That the GEE server functions were listed in 5.0.0 and that 6.3.5 has none (Sections 1, 6) |
| `li2015` | Li and Redden, *Stat Med* 2015 | Text (PMC4268228) | The definitions of the KC, MD and FG estimators and of the leverage matrix, which equal those of equation (6); the $t$ reference with clusters minus parameters; the recommendation of FG when cluster sizes vary widely (Sections 1, 2.4, 6) |
| `li2022` | Li et al., *Thorax* 2022 | Text (PMC8318721) | Design of TERECO, definition and analysis of the dyspnoea outcome, the percentages and risk ratios of its Table 2 (Section 5) |
| `lu2007` | Lu et al., *Biometrics* 2007 | Abstract | That the MD estimator generally overestimates the variance (Section 6) |
| `thompson2021` | Thompson et al., *SMMR* 2021 | Abstract | FG unbiased with more than 12 clusters, conservative with fewer, in stepped-wedge trials (Sections 1, 2.4, 6) |
| `kahan2014` | Kahan, *BMC Med Res Methodol* 2014 | Abstract | That centre effects are usually accounted for; inflated type I error of the robust standard error with centres as clusters (Sections 5.2, 6) |
| `liang1986`, `zeger1988` | Liang and Zeger; Zeger, Liang and Albert | Record | The GEE, its moment estimators and the sandwich (Section 2.1) |
| `mancl2001`, `kauermann2001`, `fay2001` | The three corrections | Record | Attribution of the estimators in (6); the bound 0.75 of FG. The formulas were taken as given by `li2015` and checked numerically (see below) |
| `pan2002` | Pan and Wall | Record | Named as an alternative approximation to the degrees of freedom |
| `crowder1995` | Crowder | Record | That a GEE with estimated working correlation may have no solution (Section 2.3) |
| `zou2004` | Zou | Record | Modified Poisson regression (Section 5.2) |
| `mackinnon2023` | MacKinnon, Nielsen and Webb | Record | Named as a review of resampling methods for few clusters, for linear models (Section 6) |
| `halekoh2006`, `mcdaniel2013` | geepack, geeM | Record (the packages were run) | Reference fits; the divisors $N$ and $N - p$ of the moment estimators were established by numerical agreement to $10^{-12}$ |
| `rcore2026` | R | — | Software |
| `wolfson2010`, `jones2012`, `gaye2014`, `wu2012` | Federated GLM, DataSHIELD | Record | That the federated GLM reproduces the pooled fit (Section 1) |
| `avraam2025`, `huth2023` | Disclosure in DataSHIELD | Record | Server-side thresholds; attacks combining permitted outputs (Section 3) |
| `shu2019`, `shu2020`, `luo2022a`, `luo2022c`, `yan2023`, `lin2011`, `duan2020a`, `jang2025` | Related distributed methods | Record | One-line descriptions in Section 1 |
| `bonawitz2017` | Secure aggregation | Record | Pairwise masks that cancel in the sum; modular arithmetic (Sections 3, 5.4) |
| `debray2013`, `burke2017` | One-stage and two-stage IPD meta-analysis | Record | That the two routes agree closely with large studies (Sections 1, 2.7) |
| `morris2019` | Morris, White and Crowther | Record | The reporting headings of the simulation studies |
| `emrich1991` | Emrich and Piedmonte | Record | Correlated binary data by thresholding a Gaussian vector |
| `reinhardt2021` | Dryad deposit of TERECO | Record (DOI exists) | Title, author and year as given in the data-sharing statement of `li2022` |
| `rctbench2026` | RCT Bench repository | Code | The file analysed, at commit ed9ae10 |

## Points the authors need to settle before submission

1. **Jones et al. (2013) must be read in full.** The novelty claimed in the
   Introduction depends on what that paper does not contain. Confirm that it has
   no small-sample correction of the sandwich, no treatment of the site as the
   cluster, no analysis of what the GEE messages disclose and no simulation
   against two-stage pooling; and adjust Sections 1 and 6 if it has any of them.
   The Introduction carries a comment at the place concerned.
2. **The description of `ds.gee`** rests on the public source as shown by
   rdrr.io. Check it against the repositories (`datashield/dsBetaTestClient`,
   `datashield/dsModellingClient`, and the server functions in dsBase 5.0.0),
   in particular the two statements of Section 6: explicit working correlation
   matrices and no disclosure check in the server function.
3. **Equation (6).** The three corrected estimators are written as in Section 2
   of `li2015`. Numerically, the implementation agrees with the R package
   geesmv for MD and FG (relative difference below $2 \times 10^{-7}$) and with
   a direct evaluation of (6) for all three (to $10^{-15}$). For KC the routine
   of geesmv gives different values (1.5 to 6.5% on the test data): its
   `mat.sqrt.inv` takes the eigen-decomposition of $\mathbf{I} - \mathbf{H}_i$
   as if the matrix were symmetric. The manuscript does not mention this. If
   the authors wish to, the reading of the geesmv source should be confirmed
   first.
4. **Sentences resting on records only.** The one-line descriptions of related
   work in Section 1 and the attributions in Section 3 should be checked against
   the papers by whoever signs the manuscript.
5. **The trial's own model.** That the report's risk ratios come from a Poisson
   model with log link, adjusted for centre, with an offset and standard errors
   clustered on the participant, is taken from the account of the full text.
   The first three visit-specific risk ratios are reproduced to two decimals
   without the offset; the fourth differs in the second decimal.
