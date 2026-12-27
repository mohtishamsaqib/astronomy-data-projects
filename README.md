# Astronomy data projects
Python projects using public astronomical data.

| Folder | Question | Data |
|---|---|---|
| 01-exoplanet-transit | How long is WASP-18 b's year, and how big is it? | TESS |
| 02-hubble-constant | How fast is the universe expanding? | Pantheon+ |
| 03-star-cluster | What does the Pleiades look like on an HR diagram? | Gaia DR3 |
| 04-galaxy-metallicity | Do busier galaxies have less oxygen? | SDSS DR17 |
| 05-manga-gradients | Do oxygen gradients change with galaxy mass? | MaNGA DR17 |
| 06-jwst-early-galaxies | Did galaxies 10 billion years ago have less oxygen? | JWST (DJA), SDSS |
| 07-galaxy-clocks | What limits how fast galaxies make stars? | Toy models |

## Setup
```bash
conda env create -f environment.yml
conda activate astro-projects
```
Then `cd` into a project folder and run its script.

## Acknowledgements
Code developed with help from Claude, an AI assistant.
