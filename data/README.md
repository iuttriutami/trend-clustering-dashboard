# Data

Panel of 35 regencies and municipalities of Central Java (Jawa Tengah), 2020-2024: 175 region-years, nine indicators.

| File | Content |
|---|---|
| `panel_data.csv` | Panel as first compiled; the input of the notebook |
| `panel_data_corrected.csv` | Panel used in the article, written by Section 1 of the notebook |
| `data_corrections.csv` | Every corrected or removed cell: compiled value, value used, source |
| `data_audit.csv` | Comparison of the corrected panel with the BPS yearbooks (980 values; 976 identical, 4 set to missing) |

## Columns

| Column | Indicator | Unit |
|---|---|---|
| `Kabupaten_Kota` | Regency or municipality | name |
| `Tahun` | Year | 2020-2024 |
| `PDRB` | Gross regional domestic product at constant 2010 prices | billion rupiah |
| `Kemiskinan` | Poverty rate | % |
| `Sanitasi` | Households with access to improved sanitation | % |
| `KontribusiIndustri` | Share of manufacturing in GRDP at current prices | % |
| `PertumbuhanIndustri` | Real growth of manufacturing | % |
| `JumlahIndustri` | Number of industrial establishments | count |
| `TPAK` | Labor force participation rate | % |
| `TPT` | Open unemployment rate | % |
| `IPM` | Human Development Index | index |

## Sources

BPS-Statistics Indonesia, Jawa Tengah Province:

- *Provinsi Jawa Tengah Dalam Angka 2024* and *2025*, among them Table 7.4.1 (establishments; source of that table: Dinas Perindustrian dan Perdagangan Provinsi Jawa Tengah).
- *Tinjauan PDRB Kabupaten/Kota se-Jawa Tengah Menurut Lapangan Usaha 2020* (industrial contribution in 2020).

## Missing values

- `KontribusiIndustri` 2021, all regions: no published values were found.
- `JumlahIndustri` 2024 for Banjarnegara, Klaten, Pekalongan and Pemalang: the published counts (2,443; 1,195; 1,632; 1,539) are 11% to 16% of the 2023 counts while employment rose. They are treated as missing. Section 3.7 of the article reports the results with the published values; the 2024 level baseline (Section 3.6) uses the 2023 counts, and Table S9 tests other choices.
