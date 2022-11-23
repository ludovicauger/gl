# Print gl help

gl -h

# List a GRIB file
# List a FA file

gl -l FAFILE [-m] [-g]

# List a GRIB file

gl GRIBFILE [-m] [-g]

# Convert FA files with gl

## Upper air files

```bash
gl -p FAFILE -o GRIB2FILE

```

## Surfex files

```bash
gl -p FAFILE -o GRIB1FILE -igs

```

