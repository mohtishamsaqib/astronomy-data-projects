# Do busier galaxies have less oxygen?

Stellar mass, star formation rate and gas-phase oxygen abundance in nearby
SDSS DR17 galaxies, using emission line measurements.

## Question
At the same stellar mass, do galaxies forming stars faster have lower oxygen abundance?

## Method
1. Query galaxies at redshift 0.02 to 0.1 with well-detected H-alpha, H-beta, [O III] and [N II].
2. Keep star-forming galaxies using the Kauffmann et al. (2003) BPT cut.
3. Estimate oxygen abundance with the Pettini & Pagel (2004) O3N2 and N2 calibrations.
4. Fit the mass-metallicity relation and inspect the residuals.
5. In mass bins, compare faster and slower star formers (bootstrap uncertainties).

## Run it
```bash
python analysis.py
python -m pytest
```

## Results
![BPT diagram](figures/1_bpt.png)
![Mass-metallicity relation](figures/2_mass_metallicity.png)
![Star formation split](figures/3_star_formation.png)

Numbers are in [`results/summary.txt`](results/summary.txt).

- **At low mass, faster star formers have lower oxygen abundance under both calibrations** (by about 0.05 to 0.12 dex below 10^9.5 solar masses).
- **At high mass, the calibrations disagree.** O3N2 shows a small reversal (up to +0.05 dex), but N2 shows almost no difference. I therefore do not claim a reversal.

## Limitations
- The sample is pseudo-random and limited to galaxies with clearly detected lines.
- Oxygen abundances depend on the calibration used. Both calibrations share the [N II] line, so they are not fully independent.
- SDSS fibres mostly sample galaxy centres.
- Bootstrap bars show sampling uncertainty only.
- This recovers a known relation; it is not a new discovery.

## References
- Kauffmann et al. 2003, MNRAS 346, 1055
- Pettini & Pagel 2004, MNRAS 348, L59
- Tremonti et al. 2004, ApJ 613, 898 (mass-metallicity relation)
- Mannucci et al. 2010, MNRAS 408, 2115 (fundamental metallicity relation)
- Data: SDSS DR17

## Acknowledgements
Code developed with help from Claude, an AI assistant.
