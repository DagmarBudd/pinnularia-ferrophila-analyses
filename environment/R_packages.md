# R packages

R 4.5.1, Windows x64.

```r
install.packages(c("geomorph", "RRPP", "shapes", "MASS"))
```

| Step | geomorph | RRPP | shapes | MASS |
|---|---|---|---|---|
| 3. Symmetry_R | 4.1.1 | 2.2.0 | 1.2.8 | – |
| 5. Object_symmetry_R | 4.1.2 | 2.2.6 | 1.2.8 | 7.3.65 |
| 6. Outline_replicate_R | 4.1.2 | 2.2.6 | 1.2.8 | 7.3.65 |
| 7. Shape_R | 4.1.2 | 2.2.6.9000 (development build, see `R/README.md`) | – | – |

To install an exact version from CRAN archive:

```r
install.packages("remotes")
remotes::install_version("geomorph", version = "4.1.2")
remotes::install_version("RRPP", version = "2.2.6")
```
