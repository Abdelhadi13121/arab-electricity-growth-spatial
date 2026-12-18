# Electricity consumption and economic growth in the Arab world: spatial panel evidence, 1990-2024

Replication files for Benmammar A, Benghalem A, "Electricity consumption and economic growth in the Arab world: spatial panel evidence, 1990-2024", *SN Business & Economics*.

## Run

```
Rscript run_all.R
```

R >= 4.3 with `MASS`, `numDeriv`, `jsonlite`, `readxl`, `plm`, `ggplot2` and `sf`. The full run takes about 75 minutes on two cores. It writes the clean panels to `data/clean/`, the weight matrices to `weights/`, every table to `output/tables/` and Figures 1-4 to `output/figures/`.

## Data

| File | Source |
|---|---|
| `wdi_raw_long.csv` | World Bank, World Development Indicators (API v2, last updated 8 Oct 2026, downloaded 16 Oct 2026): GDP per capita (constant 2015 US$), labour force, population, electric power consumption (kWh per capita) |
| `UN_AMA_constant2020USD_countries_20261016.xlsx` | UN Statistics Division, National Accounts Main Aggregates Database, constant 2020 US$ (GFCF and GDP) |
| `eia_intl_elec_consumption_bkwh_20261016.json` | U.S. Energy Information Administration, international electricity net consumption (used for Mauritania) |
| `ne_50m_admin_0_countries.geojson` | Natural Earth 1:50m country boundaries (Figure 1 only) |

Sample: Algeria, Bahrain, Egypt, Iraq, Jordan, Kuwait, Lebanon, Libya, Mauritania, Morocco, Oman, Qatar, Saudi Arabia, Sudan, Syria, Tunisia, United Arab Emirates and Yemen, 1990-2024.

Filled observations are flagged in the clean panels: Mauritania electricity from EIA divided by population; Sudan GFCF 1990-2007 back-cast with UN "Sudan (Former)" growth rates; Yemen GDP per capita 2019-2024 and Syria 2023-2024 extended with UN real GDP growth; Sudan labour force 2023-2024 and Lebanon 2024 extended with working-age population growth.

The electricity-interconnection weight matrix links the sample countries with a physical cross-border connection documented in World Bank (2013), *Integration of Electricity Networks in the Arab World*, Report No. ACS7124.

Contact: Abdelhadi Benghalem, a.benghalem@cu-maghnia.dz
