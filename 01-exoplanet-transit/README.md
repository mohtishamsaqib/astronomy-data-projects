# Finding a planet with TESS
Folds the TESS light curve of WASP-18 to recover the orbital period and estimate the planet's radius.

`python transit.py`

## Results
![Folded transit](figures/folded_transit.png)

- Period: **0.9415 days**
- Transit depth: 0.00787
- Planet radius: **1.06 Jupiter radii**, somewhat below the published value of about 1.2

**Limits:** flattening and the box-shaped fit affect the depth. A few points cross the dip diagonally, which I have not yet investigated. The star's radius is taken from the literature.
