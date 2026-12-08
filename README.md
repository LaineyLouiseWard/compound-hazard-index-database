# Database of compound meteorological and hydrological hazard indices

Version 1.0.0, 8 December 2026. This database holds the indices found by a scoping review that describe two or more meteorological or hydrological hazards in one value, such as drought with heatwave. Its 332 rows come from 246 articles, one row per index as used in one article, in six tabs by hazard group. Each row gives the article, the hazards, how the index joins them, its inputs and what sets the threshold or scale of each, what the index gives, the data it was computed from and where it was applied. The Definitions tab defines every column.

## Files

| File | What it holds |
| --- | --- |
| `compound_hazard_indices.xlsx` | the workbook, with every tab below |
| `csv/drought-with-rain-or-flooding.csv` | the Drought with rain or flooding tab: one row per index as used in one article (57 rows) |
| `csv/drought-with-heatwave.csv` | the Drought with heatwave tab: one row per index as used in one article (197 rows) |
| `csv/drought-with-cold-wave.csv` | the Drought with cold wave tab: one row per index as used in one article (14 rows) |
| `csv/heatwave-with-rain.csv` | the Heatwave with rain tab: one row per index as used in one article (30 rows) |
| `csv/cold-wave-with-rain.csv` | the Cold wave with rain tab: one row per index as used in one article (12 rows) |
| `csv/other-combinations.csv` | the Other combinations tab: one row per index as used in one article (22 rows) |
| `csv/input-indices.csv` | the Input indices tab: the names the articles print for the hazard indicators that indices in the index tabs are built on, whether or not the name is a published index |
| `csv/definitions.csv` | the Definitions tab: what each column holds, and the meaning of each listed value |
| `csv/datasets.csv` | the Datasets tab: one row per dataset an index row was computed from |
| `data_dictionary.csv` | every column of every tab, with its name on the web page, its group, its type, its definition and the meaning of each value the Definitions tab lists |
| `datapackage.json` | each CSV's columns, types and allowed values as a [Frictionless](https://frictionlessdata.io/) Data Package; `frictionless validate datapackage.json` tests the CSVs against it |
| `CITATION.cff` | the citation below, in a form reference managers read |
| `LICENSE` | the licences |

Each CSV has the same rows as its tab in the workbook, cell for cell. A row keeps its number from one version to
the next. An article with several indices has several rows, numbered like 3 and 3b.

## How to cite

Ward, L., Sweeney, C., White, C. J., Dunn, R. J. H., and O'Loughlin, F.: Database of compound meteorological and hydrological hazard indices, Zenodo [data set], https://doi.org/10.5281/zenodo.23951415, 2026.

The DOI leads to the newest version; each version also has its own DOI, on its Zenodo page.

The paper that describes the review, "What's in a name? A taxonomy of compound meteorological and hydrological hazard indices", is in preparation.

## Sources

Each article's DOI, title, year and journal are as Crossref gives them, its authors as Scopus gives them, and its citation
count as OpenAlex gives it; Crossref and OpenAlex release their metadata under CC0. Countries have their Natural Earth names, and hazards the codes
from the UNDRR-ISC Hazard Information Profiles (https://doi.org/10.24948/2025.05). The review found its records in
Scopus and the DAMOCLES publication list, then by citation searching in Scopus. Their titles, abstracts and keywords
came from Scopus. It took full texts from Unpaywall, Semantic Scholar, OpenAlex, Europe PMC, CORE and the
text-mining services of Elsevier, Springer Nature and Wiley. No abstract, full text or quoted passage is in these
files.

## Personal data

The `authors` column holds the published names of each article's authors, as Scopus lists them, so that each row
leads back to its article. The files contain no other personal data. To have a name corrected, write to the contact
below.

## Licence

The data are under the Creative Commons Attribution 4.0 International licence (CC BY 4.0), and the web page's code
under the MIT licence. See `LICENSE`.

## Funding and acknowledgements

This publication is based upon work from [COST Action ANTICIPATE](https://www.cost.eu/actions/CA24144/)
(CA24144), supported by COST (European Cooperation in Science and Technology; [www.cost.eu](https://www.cost.eu)).
L.W. is supported by the Decarb-AI Innovate for Ireland Centre, supported by AIB and Research Ireland
(25/I4I-TC/13542).

## Contact

lainey.ward1@ucdconnect.ie

The files were built on 8 December 2026 from the workbook in commit 62cc923.
