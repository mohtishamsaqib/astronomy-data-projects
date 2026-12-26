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
Running the script saves figures to `figures/`.


Numbers are written to `results/summary.txt`.

**Notebook result (4,990 galaxies before the star-forming cut, O3N2):** below about 10^9.7 solar masses, faster star formers had lower median oxygen abundance.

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
