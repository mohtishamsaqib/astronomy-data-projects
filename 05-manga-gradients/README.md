# How do oxygen gradients depend on galaxy mass?

A spatially resolved study of nearby galaxies with SDSS-IV MaNGA (DR17).

## Method
- MaNGA main sample, axis ratio above 0.5, 61-fibre bundles or larger.
- Random sample balanced across five stellar mass bins.
- Star-forming spaxels: Kauffmann et al. (2003) cut and H-alpha equivalent width above 6 A.
- Median oxygen abundance in radius bins from 0.5 to 2 R_e, then a straight-line slope.
- Two calibrations (O3N2 and N2), bootstrap intervals on the median gradient.

## Run it
```bash
python gradients.py --n 10
python gradients.py --n 100
python -m pytest
```

## Results
Running the script saves figures to `figures/`.


**Run of 100 galaxies (59 usable), median gradient in dex per R_e**

| log mass | O3N2 | N2 | galaxies |
|---|---|---|---|
| 9.0-9.5 | -0.090 | -0.065 | 17 |
| 9.5-10.0 | -0.100 | -0.074 | 10 |
| 10.0-10.5 | -0.106 | -0.038 | 14 |
| 10.5-11.0 | -0.077 | -0.029 | 13 |
| 11.0-11.5 | -0.026 | -0.014 | 5 |

Gradients are typically negative. I did not find a clear dependence on mass.

## Limitations
- Galaxies without enough star-forming spaxels drop out (see figure 3).
- Both calibrations use [N II], so they are not fully independent.
- MaNGA's spatial resolution blurs and flattens gradients, especially in small galaxies.
- Neighbouring spaxels are correlated.
- Stellar mass bins are balanced, so the sample does not reflect how common each mass is.

## Context
Gradients and their mass dependence have been studied before, for example by
Sanchez et al. (2014) and Belfiore et al. (2017). Compare your results with theirs.

## Acknowledgements
Code developed with help from Claude, an AI assistant.
