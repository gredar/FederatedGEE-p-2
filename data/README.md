# Data

`trial14.csv` is the participant-level file of the TERECO trial (Li et al.,
*Thorax* 2022;77:697-706, doi:10.1136/thoraxjnl-2021-217382) as distributed by
the RCT-Bench collection (`BingkaiWang/RCT_Bench-main`, commit `ed9ae10`,
file `cleaned_data/trial14.csv`); `trial14_dictionary.csv` is its data
dictionary from the same commit. The trial investigators deposited the data at
Dryad (doi:10.5061/dryad.59zw3r27n).

- MD5 of `trial14.csv`: `ee994c9ed90e8d0f47fcd647fa5814f9`
- 119 participants (rows), 48 variables; three centres (`X_center_0w`).

The two files are not tracked by git (see `.gitignore`): RCT-Bench states no
licence, and the terms of reuse are those of the original deposit. If
`trial14.csv` is absent, `code/03_application_tereco.Rmd` downloads it from the
commit above and checks the MD5 before using it.
