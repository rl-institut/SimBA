# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Template:
```
## [0.0.0] - Name of Release - 20YY-MM-DD

### Added
- [(#)]()
### Changed
- [(#)]()
### Removed
- [(#)]()
```

## [Unreleased]

### Changed
- **Breaking:** all energy prices are in ct/kWh, including `price_csv` values after `factor` (requires SpiceEV `dev` with ct/kWh price series); capex per kWh stays in €/kWh
- example price time series scaled to ct/kWh, `price_csv` `factor` set to 1 in all examples
- random price signals and default grid connector cost in ct/kWh
- `variable_*` cost calculation without price series falls back to the matching `fixed_*` method with a warning (previously electricity costs were reported as 0)
### Removed
- fallback from station price series to SpiceEV's price column in the cost calculation
