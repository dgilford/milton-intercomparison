# Code supporting "Intercompared Methods Estimate that Climate Change Made Hurricane Milton (2024) More Intense" by Gilford et al. (_submitted_)

Codebase for an intercomparison of attribution methods estimating the human contributions to a hurricane's intensity, using Hurricane Milton (2024) as a case study. Each method estimates the change in maximum sustained wind per 1°C of anthropogenic global warming, at Milton's lifetime maximum intensity and at landfall. The methods are ordered from most to least conditioned on the observed storm's characteristics and environment:

| Method | Approach |
|---|---|
| WRF | Regional model simulations of Milton with and without human-caused warming |
| CSI: TCs | Climate Central's Climate Shift Index for tropical cyclones: attributable ocean warming carried through potential intensity |
| IRIS | Return periods in a synthetic storm set under 2024 and pre-industrial potential intensity |
| Track-based analog | Synthetic storms that follow Milton's track, compared between periods |
| SLP-based analog | 10-m winds from ERA5 days with pressure patterns like Milton's, compared between periods |

**Results:** after a run, inidivudal method estimates will be found in `data/outputs/synthesis/authoritative_records.csv` (m/s, ±1σ, with each method's warming level) and their synthesis is provided in `data/outputs/synthesis/meta_analysis/small_sample_summary.csv`.

## Reproduce the tables and figures

You need conda or mamba, about 2 GB of disk space and an internet connection (the maps download coastlines on first use).

1. **Create the environment.** It pins the versions behind the published numbers.
   ```bash
   conda env create -f environment.yml
   conda activate milton
   ```
   On an Apple Silicon Mac, use the Intel build: `CONDA_SUBDIR=osx-64 conda env create -f environment.yml`.
2. **Add the data.** This repository holds code only. Download the Zenodo data deposit ([doi:10.5281/zenodo.25245263](https://doi.org/10.5281/zenodo.25245263)) and copy its `data/` folder over the one here.
3. **Add two files that we cite rather than redistribute:**

   | Save as | Source |
   |---|---|
   | `data/inputs/observations/IBTrACS.NA.v04r01.nc` | [NOAA IBTrACS v04r01, North Atlantic](https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/netcdf/IBTrACS.NA.v04r01.nc) |
   | `data/inputs/observations/HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv` | [Met Office HadCRUT.5.0.2.0, annual global series](https://www.metoffice.gov.uk/hadobs/hadcrut5/data/HadCRUT.5.0.2.0/analysis/diagnostics/HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv) |

4. **Run everything.** It stops at the first error; each step writes a log to `logs/`.
   ```bash
   bash reproduce.sh
   ```
   **Timing:** about 2 minutes on a Linux server, with a peak memory of 1.2 GB (one run from a fresh copy, using under two cores on average). Two of the 20 steps take most of the time:
   - step 3, the IRIS summary, takes about 1 minute;
   - step 20, the figures notebook, takes about 30 seconds, including the coastline download on first use.

   Every other step takes 4 seconds or less. Creating the environment (step 1) is not included.

Results are written to `data/`. The paper's figures are `fig1`–`fig3` and `figS1`–`figS18` in `paper_figures/pdf/` and `paper_figures/png/`, and its tables are `table1`, `table2` and `tableS1`–`tableS3` in `paper_figures/tables/`.

**What this covers:** everything from the deposited data to every table and figure in the paper. How the deposited data were made (the model runs, each group's event selection, Climate Central's attribution system) is described in the paper and is not reproducible from this repository. `docs/ZENODO_DEPOSIT.md` lists what is deposited and what is cited.

## Where things are

| Folder or file | Contents |
|---|---|
| `reproduce.sh` | The list of steps, in order |
| `scripts/` | All calculations; index in `scripts/README.md` |
| `notebooks/figures.ipynb` | Draws the paper's figures from the scripts' outputs, one section per figure |
| `data/` | Inputs, intermediates and outputs, each by method (from the deposit; layout in `data/README.md`) |
| `docs/CONVENTIONS.md` | Reference times, units, warming levels and method definitions, with the reasons for them |
| `docs/META_ANALYSIS_GMT_SCALED.md` | Synthesis method and notation |

## Authors

| Author | Method | ORCID |
|---|---|---|
| Daniel M. Gilford\* | CSI: TCs | [![ORCID](https://img.shields.io/badge/ORCID-0000--0003--2422--0887-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0003-2422-0887) |
| Ralf Toumi | IRIS | [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--5203--1883-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0002-5203-1883) |
| Huanping Huang | WRF | [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--6153--6357-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0002-6153-6357) |
| Stella Bourdin | Track-based analogs | [![ORCID](https://img.shields.io/badge/ORCID-0000--0003--2635--5654-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0003-2635-5654) |
| Nathan Sparks | IRIS, IRIS-DM | [![ORCID](https://img.shields.io/badge/ORCID-0000--0003--2942--0845-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0003-2942-0845) |
| Harish Uppu | WRF | [![ORCID](https://img.shields.io/badge/ORCID-0009--0009--7473--0253-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0009-0009-7473-0253) |
| Mireia Ginesta | Hazus-NSI | [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--6916--9475-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0002-6916-9475) |
| Davide Faranda | SLP-based analog | [![ORCID](https://img.shields.io/badge/ORCID-0000--0001--5001--5698-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-5001-5698) |

\* Corresponding author: [dgilford@climatecentral.org](mailto:dgilford@climatecentral.org)

## Citation and license

Please cite the paper, the code and the data deposit:

> Gilford, D. M., Toumi, R., Huang, H., Bourdin, S., Sparks, N., Uppu, H., Ginesta, M., and Faranda, D.: Intercompared Methods Estimate that Climate Change Made Hurricane Milton (2024) More Intense, submitted to *Environmental Research: Climate*.
>
> Gilford, D. M., Toumi, R., Huang, H., Bourdin, S., Sparks, N., Uppu, H., Ginesta, M., and Faranda, D.: Code supporting "Intercompared Methods Estimate that Climate Change Made Hurricane Milton (2024) More Intense", Zenodo, https://doi.org/10.5281/zenodo.25427534.
>
> Gilford, D. M., Toumi, R., Huang, H., Bourdin, S., Sparks, N., Uppu, H., Ginesta, M., and Faranda, D.: Data supporting "Intercompared Methods Estimate that Climate Change Made Hurricane Milton (2024) More Intense", Zenodo, https://doi.org/10.5281/zenodo.25245263.

`CITATION.cff` holds the paper, code and data citations (GitHub's "Cite this repository" button gives them as APA and BibTeX).

- **Code (this repository) and data (the Zenodo deposit):** [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/); `LICENSE` holds the license text. Some deposited files are derived from ERA5, HadCRUT5, IBTrACS, the National Structure Inventory, FEMA Hazus via OS-Climate PhysRisk, and the FSU cyclone phase-space archive; their attribution notices are in `docs/ZENODO_DEPOSIT.md` (License and attribution).
- **Data downloaded from a cited source** (`docs/ZENODO_DEPOSIT.md`, Cited, not deposited) keep their providers' terms.

## AI disclosure

Daniel Gilford ([@dgilford](https://github.com/dgilford)) designed and reviewed the work in this repository, and Claude built the code and drafted the documentation ([spectrum of involvement](https://www.youtube.com/watch?v=vmZLaXgjPCw): 5).
