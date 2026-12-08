# Cloud-tracking for UCLALES

[![Build
Status](https://travis-ci.com/leifdenby/uclales-cloud-tracking.svg?branch=master)](https://travis-ci.com/leifdenby/uclales-cloud-tracking)

This repo contains tools for tracking convective clouds in simulations run with
[UCLALES](https://github.com/uclales/uclales/). It is a separate fork and
rewrite of large part of the original cloud tracking code developed by Thijs
Heus.

## Installation

To compile `netcdf4` is required (e.g. load with `module load netcdf4` or
install dependencies with conda `python .conda/environment.yml.meta`)

Build with cmake, e.g.

```bash
> mkdir build
> cd build/
> cmake ..
> make
```

To make the documentation `Doxygen` will be required, build with

```bash
> mkdir build
> cd build/
> cmake -DBUILD_DOC=ON ..
> make
```

## Testing

Tests a written in python including util to generate synthetic input files. All
tests are in `tests/`. Run the tests with

```bash
> mkdir build
> cd build/
> cmake ..
> make check
```

## Licence and origin

This code is a fork and rewrite of the cloud-tracking code that Thijs Heus
wrote for UCLALES. That code is in the UCLALES repository
(<https://github.com/uclales/uclales>) under `misc/analysis/tracking`, and the
tracking method is described in:

> Heus, T. and Seifert, A. (2013): Automated tracking of shallow cumulus clouds
> in large domain, long duration large eddy simulations, *Geosci. Model Dev.*,
> 6, 1261–1273, <https://doi.org/10.5194/gmd-6-1261-2013>

The original versions of the tracking routines are kept in `orig_src/` for
reference.

Like UCLALES, whose source files are distributed under the GNU General Public
License version 3 or (at your option) any later version, this code is licensed
under the GNU General Public License v3.0 or later. See [`LICENSE`](LICENSE)
for the full text.

Some bundled helper files keep their own permissive licences:
`cmake/Modules/FindNetCDF.cmake` (adapted from the Quinoa project, Los Alamos
National Security, LLC) and `.conda/create_env.py` (MIT licence, Silvan
Melchior).
