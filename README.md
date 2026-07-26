# Moon Shadow Calculator

Find where on the Moon a photo could have been taken, from the length of a shadow and a moment in time. It is the lunar counterpart to shadow-based geolocation on Earth: give it an object height and its shadow length (or the Sun's altitude directly) plus a UTC date and time, and it draws the ring of all places on the Moon where that shadow could fall.

**Live tool:** `https://YOUR-USERNAME.github.io/moon-shadow-calculator/`
(enable GitHub Pages on this repository, serving from the main branch root, then replace YOUR-USERNAME)

Or simply open `index.html` in any browser. It is a single self-contained file. Nothing is uploaded; everything runs locally in your browser.

## What it does
- Enter a shadow (object height and shadow length) or a Sun altitude, plus a UTC date and time.
- It computes the sub-solar point on the Moon (the point where the Sun is straight overhead) and draws the ring of all locations with that same Sun height.
- Flat-map and globe views, day and night shading, and the lunar maria and ray craters for orientation.
- Presets for the Apollo 11, 15, 16 and 17 landings and others; each drops the ring on the real landing site.
- A hands-on panel to measure a shadow directly on a photo and compare it with the known Sun angle.

## How it works
An upright object of height `h` casting a shadow of length `L` fixes the Sun's altitude `a` through `L / h = cot(a)`. The Moon has no atmosphere, so there is no refraction to correct. At any instant the set of surface points with a given Sun altitude is a circle centred on the sub-solar point, at an angular radius of `90 degrees - a`. The tool computes the sub-solar point from the date and time, then draws that circle.

## Accuracy and validation
The astronomy (Meeus solar and lunar series, plus the IAU / WGCCRE lunar rotation model with physical librations) was cross-checked against the astropy ephemeris over 3,000 dates spanning 1969 to 2035: the sub-solar point agrees to a maximum of 0.45 km on the surface (RMS 0.16 km), and the lunar position matches to 0.3 arc-seconds. The lunar orientation is independently anchored to known physical constants (the pole sits 1.54 degrees from the ecliptic pole; the libration stays within the known optical limits). Full details are in `Methods_and_Validation.md`, and every number can be reproduced with the scripts in `validation/`.

## Repository contents
- `index.html` - the tool, a single self-contained file.
- `Methods_and_Validation.md` - formulas, conventions, sources, limitations and validation numbers.
- `validation/meeus_moon.py` - reference Python engine (standard library only).
- `validation/moon_core.js` - reference JavaScript engine, identical to the code embedded in the page.
- `validation/subsolar_truth.py` - astropy-based independent engine used as the cross-check.
- `validation/meeus_audit.py` - runs the full validation suite.
- `validation/requirements.txt` - Python packages for the validation scripts.

## Reproduce the validation
```
cd validation
pip install -r requirements.txt
python meeus_audit.py
```

## Limitations
- It models the Moon as a smooth sphere and ignores local slope and terrain. That terrain effect is at the kilometre scale and is the main real-world uncertainty, larger than the sub-kilometre astronomical error.
- The measure-a-shadow panel is a demonstration of the method and its limits. Measuring shadows in photographs is hard, and the tool cannot prove or disprove where a photo was taken.

## Credits
Inspired by [Bellingcat's ShadowFinder](https://github.com/bellingcat/ShadowFinder), which does shadow-based geolocation for Earth. Apollo photographs are courtesy of NASA and are in the public domain.

## Author
Kjeld Staps - [@kjeldstaps](https://x.com/kjeldstaps)

## License
Released under the MIT License. See `LICENSE`.
