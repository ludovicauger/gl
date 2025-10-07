# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [unreleased]

### Added
- Updates LUMI GNU compilation to use official ecCodes 2.41.0 installation [\#40](https://github.com/destination-earth-digital-twins/gl/pull/40) (@KristianHMoller)

## [gl-v1.8.0]

### Fixed 
- Updates path to IAL installations [\#39](https://github.com/destination-earth-digital-twins/gl/pull/39) (@pardallio)


## [gl-v1.7.3]

### Fixed 
- Correct LSM detection scheme to capture inconsistencies[\#38](https://github.com/destination-earth-digital-twins/gl/pull/38) (@uandrae)

## [gl-v1.7.2]

### Fixed 
- Further corrections on extrapolation implementation. Reduces the increase in cost introduced in v1.7.1.[\#36](https://github.com/destination-earth-digital-twins/gl/pull/36) (@uandrae)

## [gl-v1.7.1]

### Fixed 
- Correct extrapolation implementation[\#35](https://github.com/destination-earth-digital-twins/gl/pull/35) (@uandrae)

## [gl-v1.7.0]

### Added 
- Added ATOS GNU compilation workflow [\#34](https://github.com/destination-earth-digital-twins/gl/pull/34) (@pardallio)

## [gl-v1.6.0]

### Changed
- Correct GRIB encoding to match fullpos output [\#31](https://github.com/destination-earth-digital-twins/gl/pull/31) (@uandrae)
- Updated to using ecCodes 2.41 on ATOS [\#32](https://github.com/destination-earth-digital-twins/gl/pull/32) (@KristianHMoller)

## [gl-v1.5.0]

### Added
- Option to control FA compression via `nvgrib_nl` namelist variable [\#28](https://github.com/destination-earth-digital-twins/gl/pull/28) (@BertvanUlft)

## [gl-v1.4.0]

### Added
- Introdce support for lumi compilation with GNU compiler [\#29](https://github.com/destination-earth-digital-twins/gl/pull/29) (@pardallio)

## [gl-v1.3.1]

### Fixed
- Re-updgrade compilation to use eccodes v2.39 on ATOS [\#26](https://github.com/destination-earth-digital-twins/gl/pull/26) (@KristianHMoller)

## [gl-v1.3.0]

### Added
- Introdce pipelines for lumi [\#21](https://github.com/destination-earth-digital-twins/gl/pull/21) (@pardallio)

## [gl-v1.2.0]

### Changed
- Upgrade compilation to use eccodes v2.39 [\#22](https://github.com/destination-earth-digital-twins/gl/pull/22) (@jacobsnoeijer)

## [gl-v1.1.2]

### Fixed
- Correct for erroneous compilation

## [gl-v1.1.1]

### Fixed
- Update compile/linker flags to support Cy49 and some other bugfixes [\#18](https://github.com/destination-earth-digital-twins/gl/pull/18) (@jacobsnoeijer, @ovignes)
- Fix for change in EcCodes scanning mode keyword convention [\#17](https://github.com/destination-earth-digital-twins/gl-Workflow/pull/17) (@uandrae)
- Fix build from forks (@pardallio)

## [gl-v1.1.0]

### Changed

- Make the clustering code more flexible w.r.t levels and parameters [\#15](https://github.com/destination-earth-digital-twins/gl-Workflow/pull/15) (@ingelf)

## [gl-v1.0.0]

### Added

- Added pipeline for GitHub Actions and introduced versioning


### Changed

- Removed `prg` form makefile dendencies to avoid compiling all the programs object files.
