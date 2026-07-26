# Moon Shadow Calculator — Methods and Validation

**Author:** Kjeld Staps  ·  **Contact:** @kjeldstaps (X/Twitter)
**Document purpose:** a complete, reviewable description of the formulas, coordinate
conventions, sources, limitations, and independent validation of the Moon Shadow
Calculator, prepared for expert review.

---

## 1. What the tool computes

Given a shadow (either an object height plus its shadow length, or a Sun altitude
directly) and a UTC date and time, the tool finds every selenographic location where
that shadow could occur, and draws it as a ring on an equirectangular map or an
orthographic globe of the Moon. A separate mode lets the user measure a shadow
directly on a photograph, so that the location becomes an output rather than an input.

---

## 2. Conventions

- **Selenographic longitude:** east positive (IAU planetographic convention for the
  Moon), range -180 deg to +180 deg, zero at the mean sub-Earth meridian. Near side is
  near 0 deg, far side near +/-180 deg.
- **Selenographic latitude:** north positive.
- **Time:** input is UTC. It is converted to Terrestrial Time (TT) using Delta-T for
  evaluation of the ephemeris and the rotation model.
- **Reference frame:** J2000 mean equator and equinox, aligned with the ICRF to within
  about 0.02 arcsec (the frame bias is neglected, well below the model error).
- **Lunar radius:** 1737.4 km (IAU mean radius), giving 30.34 km of surface arc per degree.

---

## 3. Physics of the shadow ring

The Moon has no appreciable atmosphere, so there is no atmospheric refraction to correct.

For an upright object of height `h` on flat, level ground casting a shadow of length `L`:

```
    L / h = cot(a)          =>          a = arccot(L / h)
```

where `a` is the Sun's altitude (elevation angle) above the local horizon.

Because the Sun is effectively at infinity relative to the Moon, the Sun's altitude at a
surface point equals 90 deg minus the angular distance from that point to the sub-solar
point (the point where the Sun is at the zenith). Therefore the set of all points with a
given altitude `a` is a small circle centred on the sub-solar point with angular radius

```
    z = 90 deg - a           (the Sun's zenith distance)
```

That circle is the ring of possible locations. Its surface-arc radius is
`z(deg) x 30.34 km`.

---

## 4. Astronomical model

### 4.1 Time
- Julian Day from the calendar date (Meeus, *Astronomical Algorithms*, Ch. 7).
- Delta-T = TT - UT1, in seconds. Historical branches follow Espenak and Meeus. The
  modern branch is fitted to observed IERS values: it reproduces 2005 through 2024 to
  better than 0.5 s and holds flat at about 69.1 s, consistent with no leap second having
  been added since the end of 2016. The effect of the entire Delta-T uncertainty on the
  sub-solar point is below 0.03 km.

### 4.2 Solar position (Meeus Ch. 25, low precision)
Geometric mean longitude, mean anomaly and eccentricity of the Earth's orbit; equation of
the centre; true longitude; apparent longitude corrected for aberration (-0.00569 deg) and
the leading nutation term (-0.00478 sin Omega); Sun-Earth distance in AU. Stated accuracy
is about 0.01 deg in longitude. Measured here at better than 30 arcsec against astropy
(Section 5.2).

### 4.3 Lunar position (Meeus Ch. 47, main ELP terms)
Mean elements (mean longitude L', mean elongation D, solar mean anomaly M, lunar mean
anomaly M', argument of latitude F); the 60-term longitude and distance series (Table 47.A)
and the 60-term latitude series (Table 47.B); the eccentricity factor E for terms that
depend on the solar anomaly; and the additive terms A1, A2, A3. The apparent ecliptic
longitude includes the leading nutation terms. Measured here at 0.3 arcsec in longitude and
0.1 arcsec in latitude against astropy (Section 5.2).

### 4.4 Frame reduction (ecliptic of date to J2000 equatorial)
Meeus gives ecliptic coordinates referred to the mean equinox of date. These are reduced to
J2000 by removing the general precession in longitude,
`p = (5028.796195 T + 1.1054348 T^2)` arcsec, and rotating by the J2000 mean obliquity
`eps0 = 23.4392911 deg`. Over 1970 to 2035 the resulting Moon direction matches astropy with
no growing (precession-like) trend, confirming the sign and magnitude of this reduction.

### 4.5 Lunar orientation (IAU / WGCCRE rotation model)
The Moon's pole right ascension `alpha0`, declination `delta0`, and prime-meridian angle `W`
are computed from `d = JD(TT) - 2451545` and `T = d/36525`, including the thirteen periodic
E-terms that represent the physical libration. The mean rotation coefficient of `W` is
13.17635815 deg/day, equal to the sidereal rotation rate (360 / 27.321661 days). These
elements define the Moon's mean-Earth / polar-axis (ME) body-fixed frame.

### 4.6 Sub-solar and sub-Earth points
Body-fixed axes are built from `(alpha0, delta0, W)`: the z axis is the pole, the x axis is
the prime meridian (the node of the lunar equator on the ICRF equator rotated by `W`), and
the y axis is `z cross x` (pointing 90 deg east). A direction vector expressed in this frame
yields a selenographic longitude and latitude.

- **Sub-solar point:** the unit vector from the Moon's centre to the Sun, `(r_Sun - r_Moon)`,
  expressed in the body-fixed frame.
- **Sub-Earth point (optical + physical libration):** the unit vector `(-r_Moon)`, expressed
  the same way.
- **Sun altitude at any (lat, lon):** 90 deg minus the great-circle angular distance from
  that point to the sub-solar point.

---

## 5. Validation

All numbers below are reproduced by the included script `meeus_audit.py`. The independent
cross-check library is astropy, which uses its own code (ERFA) and its own ephemeris.

### 5.1 Code integrity
- The math embedded in the web page is behaviour-identical to the standalone reference
  engine: maximum difference 0.003 arcsec over 500 random dates.
- The Python reference and the JavaScript reference agree to 0.003 arcsec.

### 5.2 Positions versus astropy (independent ephemeris)
- Moon apparent ecliptic longitude / latitude: maximum 0.3 arcsec / 0.1 arcsec.
- Sun apparent ecliptic longitude: maximum about 30 arcsec (within the Meeus low-precision
  specification).

### 5.3 Orientation, anchored to independent physical facts
These checks do not share code with the position series, and target the one place a shared
bug could otherwise hide.
- The model lunar pole lies 1.51 to 1.58 deg from the ecliptic pole. The physical mean
  obliquity of the lunar equator to the ecliptic is 1.543 deg. (Confirms the pole direction.)
- The optical-plus-physical libration ranges come out longitude -7.96 to +7.93 deg and
  latitude -6.79 to +6.82 deg. The known optical libration limits are about +/-7.9 deg and
  +/-6.9 deg. (Confirms both the pole and the prime-meridian placement.)
- The sub-Earth latitude from the full pipeline matches the pole-only geometric value
  (astropy Earth direction dotted with the IAU pole) to 0.24 arcmin.
- Meeus worked example, 1992 April 12 at 0h TD: this tool gives libration
  l = -1.224 deg, b = +4.174 deg; Meeus gives l = -1.23 deg, b = +4.20 deg.

### 5.4 Sub-solar point, end to end
- Versus astropy over 3,000 dates spanning 1969 to 2035: maximum 0.45 km, RMS 0.16 km.
- Geometric identity: the angular separation between the sub-solar and sub-Earth points
  equals the Sun-Moon-Earth phase angle to 1e-12 deg. This confirms that the orientation
  transform is a proper (angle-preserving) rotation.
- The sub-solar latitude stays within +/-1.58 deg, the physical limit set by the 1.543 deg
  obliquity.

### 5.5 Reference table (verify these against JPL Horizons or Skyfield)

Instants are given in UTC unless marked TD. Longitudes are east positive.

| Instant (UTC/TD)        | Note               | Sub-solar lon | lat    | Sub-Earth lon | lat    | Illum |
|-------------------------|--------------------|--------------:|-------:|--------------:|-------:|------:|
| 2000-01-01 12:00:00     | J2000 epoch        |    -117.820   |  0.622 |      5.017    | -6.722 |  23%  |
| 1969-07-21 03:50:00     | Apollo 11 EVA      |      98.944   |  1.291 |     -7.294    |  2.147 |  36%  |
| 1972-12-12 20:00:00     | Apollo 17 EVA      |      94.033   | -0.736 |     -7.417    | -5.339 |  40%  |
| 1992-04-12 00:00:00 TD  | Meeus 1992 example |      67.899   |  1.450 |     -1.224    |  4.174 |  68%  |
| 2020-06-01 00:00:00     | modern             |      62.700   | -0.510 |     -2.504    | -6.725 |  71%  |
| 2026-07-25 12:00:00     | current            |      46.756   |  0.781 |      1.587    |  6.502 |  85%  |

At every one of these instants the tool agrees with astropy to between 0.02 and 0.21 km.

---

## 6. Independent reproduction recipes for reviewers

- **JPL Horizons:** target 301 (Moon), observer ephemeris. Quantity 15 (Solar
  sub-longitude and sub-latitude) returns the sub-solar point in the IAU_MOON frame;
  quantity 14 (Observer sub-longitude and sub-latitude) returns the sub-Earth (libration)
  point. Compare with the reference table in Section 5.5.
- **Skyfield:** load a DE ephemeris (for example de440s.bsp), the lunar orientation binary
  PCK (moon_pa) and the frame kernel, build the MOON_ME frame, and evaluate
  `(sun - moon).at(t).frame_latlon(frame)` for the sub-solar point.
- **astropy:** geocentric `get_body` positions combined with the IAU rotation, exactly as in
  the included `subsolar_truth.py`.

---

## 7. Limitations (deliberate and quantified)

- **Spherical Moon.** The model treats the Moon as a smooth sphere and ignores local slope
  and relief. A ground slope of `s` degrees toward or away from the Sun shifts the inferred
  Sun altitude by roughly `s` degrees. This terrain effect is at the kilometre scale and is
  the dominant real-world uncertainty, larger than the sub-kilometre astronomical error.
- **Solar model.** The 0.01 deg accuracy of the low-precision solar series is the floor of
  the astronomical accuracy; it is still far below the terrain effect.
- **Photo measurement mode.** It assumes an upright object on flat, level ground whose shadow
  lies across the picture. Foreshortening (a shadow pointing toward or away from the camera)
  and non-vertical objects introduce large errors. The tool reports the resulting offset
  honestly rather than hiding it.
- **Case-study auto tiles versus measure mode.** The auto tiles feed the known landing site
  in to pick the Sun angle, so they are a self-consistency demonstration, not a proof. The
  measure-your-own-shadow mode is the genuinely independent test, because the location is an
  output.
- **No topocentric parallax term** is required: the sub-solar point is a geometric point on
  the lunar surface and does not depend on the observer's position.

---

## 8. Sources

- Jean Meeus, *Astronomical Algorithms*, 2nd edition (chapters 7, 21, 22, 25, 47, 53).
- IAU Working Group on Cartographic Coordinates and Rotational Elements (Archinal et al.,
  2011 and 2018 reports): lunar rotation model.
- IERS Earth-orientation data and Espenak and Meeus polynomials for Delta-T.
- The Astropy Project (with the built-in ERFA-based ephemeris), used as the independent
  cross-check.
- IAU mean lunar radius 1737.4 km.

---

## 9. Files in this package

- `moon-shadowfinder.html` — the calculator, a single self-contained file.
- `meeus_moon.py` — reference Python engine (no external ephemeris).
- `moon_core.js` — reference JavaScript engine, identical in behaviour to the code embedded
  in the web page.
- `subsolar_truth.py` — astropy-based independent engine used as the cross-check.
- `meeus_audit.py` — the full validation suite that reproduces every number in Section 5.
