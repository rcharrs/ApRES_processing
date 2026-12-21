# ApRES_seismic_processing

Codes to process **ApRES** (phase-sensitive FMCW radar) and **active-source seismic** data on ice shelves: ice thickness, basal melt rates, water column thickness and seabed elevation. Developed for Roi Baudouin Ice Shelf, East Antarctica (see Charrassin et al., in prep).

## Repository structure

```
ApRES_seismic_processing/
├── ApRES/
│   ├── ApRES_survey/        Python
│   └── ApRES_time_series/   MATLAB
└── SEISMIC/                 MATLAB
```

| Folder | Purpose | Main outputs |
|---|---|---|
| [`ApRES/ApRES_survey`](ApRES/ApRES_survey) | Basal reflector picking along moving-radar profiles, with optional ω-k migration and manual guide points | Ice thickness and bed elevation profiles |
| [`ApRES/ApRES_time_series`](ApRES/ApRES_time_series) | Tracking of the ice base and internal layers at a fixed site | Basal melt rate and compression rate time series |
| [`SEISMIC`](SEISMIC) | Ice base and seabed picking on seismic shots, combined with ApRES ice thickness | Water column thickness and seabed elevation |

The seismic processing takes an ApRES-derived ice thickness raster as input, which links it to the survey data.

Each folder has its own README with inputs, usage and method.

## Requirements

- **Python:** `numpy`, `scipy`, `matplotlib`, `pyproj`, `rasterio`
- **MATLAB:** Mapping, Signal Processing and Statistics Toolboxes, plus the ApRES processing functions

## Credits

The preliminary ApRES time series codes are by Keith Nicholls.

## Citation

Charrassin et al., in prep.

## License

TBD
