"""
Ground-truth engine: selenographic sub-solar (and sub-Earth) point on the Moon.
Positions come from astropy's built-in ephemeris; the Moon's body orientation
comes from the IAU WGCCRE lunar rotation model. Used to verify the from-scratch
Meeus implementation that will go into the web tool.
"""
import numpy as np
from astropy.coordinates import get_body, solar_system_ephemeris
from astropy.time import Time

solar_system_ephemeris.set('builtin')

DEG = np.pi / 180.0

def iau_moon_orientation(jde_tt):
    """Return (alpha0, delta0, W) in degrees for the Moon (IAU 2009/2015 model)."""
    d = jde_tt - 2451545.0
    T = d / 36525.0
    E = {
        1: 125.045 - 0.0529921 * d,
        2: 250.089 - 0.1059842 * d,
        3: 260.008 + 13.0120009 * d,
        4: 176.625 + 13.3407154 * d,
        5: 357.529 + 0.9856003 * d,
        6: 311.589 + 26.4057084 * d,
        7: 134.963 + 13.0649930 * d,
        8: 276.617 + 0.3287146 * d,
        9: 34.226 + 1.7484877 * d,
        10: 15.134 - 0.1589763 * d,
        11: 119.743 + 0.0036096 * d,
        12: 239.961 + 0.1643573 * d,
        13: 25.053 + 12.9590088 * d,
    }
    s = {k: np.sin(v * DEG) for k, v in E.items()}
    c = {k: np.cos(v * DEG) for k, v in E.items()}

    a0 = (269.9949 + 0.0031 * T - 3.8787 * s[1] - 0.1204 * s[2] + 0.0700 * s[3]
          - 0.0172 * s[4] + 0.0072 * s[6] - 0.0052 * s[10] + 0.0043 * s[13])
    d0 = (66.5392 + 0.0130 * T + 1.5419 * c[1] + 0.0239 * c[2] - 0.0278 * c[3]
          + 0.0068 * c[4] - 0.0029 * c[6] + 0.0009 * c[7] + 0.0008 * c[10]
          - 0.0009 * c[13])
    W = (38.3213 + 13.17635815 * d - 1.4e-12 * d * d + 3.5610 * s[1]
         + 0.1208 * s[2] - 0.0642 * s[3] + 0.0158 * s[4] + 0.0252 * s[5]
         - 0.0066 * s[6] - 0.0047 * s[7] - 0.0046 * s[8] + 0.0028 * s[9]
         + 0.0052 * s[10] + 0.0040 * s[11] + 0.0019 * s[12] - 0.0044 * s[13])
    return a0 % 360.0, d0, W % 360.0

def body_fixed_lonlat(v_icrf, a0, d0, W):
    """Express inertial (ICRF) direction v in the Moon body-fixed frame.
    Returns (lon_east_deg, lat_deg)."""
    a0r, d0r, Wr = a0 * DEG, d0 * DEG, W * DEG
    pole = np.array([np.cos(d0r) * np.cos(a0r),
                     np.cos(d0r) * np.sin(a0r),
                     np.sin(d0r)])
    node = np.array([-np.sin(a0r), np.cos(a0r), 0.0])  # RA = a0 + 90
    east_at_node = np.cross(pole, node)
    x_bf = np.cos(Wr) * node + np.sin(Wr) * east_at_node  # prime meridian (lon 0)
    x_bf /= np.linalg.norm(x_bf)
    z_bf = pole
    y_bf = np.cross(z_bf, x_bf)  # 90 deg east
    xc = np.dot(v_icrf, x_bf)
    yc = np.dot(v_icrf, y_bf)
    zc = np.dot(v_icrf, z_bf)
    lon = np.degrees(np.arctan2(yc, xc))
    lat = np.degrees(np.arctan2(zc, np.hypot(xc, yc)))
    if lon > 180:
        lon -= 360
    if lon <= -180:
        lon += 360
    return lon, lat

def subpoints(time_iso, scale='utc'):
    t = Time(time_iso, scale=scale)
    jde_tt = t.tt.jd
    moon = get_body('moon', t).cartesian.xyz.to('km').value   # geocentric
    sun = get_body('sun', t).cartesian.xyz.to('km').value     # geocentric
    moon_to_sun = sun - moon
    moon_to_earth = -moon
    us = moon_to_sun / np.linalg.norm(moon_to_sun)
    ue = moon_to_earth / np.linalg.norm(moon_to_earth)
    a0, d0, W = iau_moon_orientation(jde_tt)
    ss_lon, ss_lat = body_fixed_lonlat(us, a0, d0, W)
    se_lon, se_lat = body_fixed_lonlat(ue, a0, d0, W)
    phase = np.degrees(np.arccos(np.clip(np.dot(us, ue), -1, 1)))
    illum = (1 + np.cos(phase * DEG)) / 2
    def sep(l1, b1, l2, b2):
        l1, b1, l2, b2 = [x * DEG for x in (l1, b1, l2, b2)]
        return np.degrees(np.arccos(np.clip(
            np.sin(b1)*np.sin(b2) + np.cos(b1)*np.cos(b2)*np.cos(l1-l2), -1, 1)))
    subsep = sep(ss_lon, ss_lat, se_lon, se_lat)
    return dict(subsolar=(ss_lon, ss_lat), subearth=(se_lon, se_lat),
                phase=phase, illum=illum, subsep=subsep)

if __name__ == '__main__':
    print("=== Today (2026-07-22 00:00 UTC) ===")
    r = subpoints('2026-07-22T00:00:00')
    for k, v in r.items():
        print(f"  {k}: {v}")

    print("\n=== VERIFY 1: sub-point separation should equal phase angle ===")
    for date in ['2026-01-15T12:00:00', '2026-03-03T00:00:00',
                 '2026-06-29T18:00:00', '2025-11-05T06:00:00']:
        r = subpoints(date)
        print(f"  {date}: phase={r['phase']:.4f}  subsep={r['subsep']:.4f}  "
              f"diff={abs(r['phase']-r['subsep']):.2e}")

    print("\n=== VERIFY 2: sub-solar latitude must stay within +/-1.6 deg ===")
    lats = []
    base = Time('2026-01-01T00:00:00')
    for k in range(0, 400, 3):
        tj = (base.jd + k)
        r = subpoints(Time(tj, format='jd').isot)
        lats.append(r['subsolar'][1])
    print(f"  min={min(lats):.3f}  max={max(lats):.3f}  (physical limit ~1.54)")

    print("\n=== VERIFY 3: Meeus example 1992-04-12 00:00 TD ===")
    print("  Meeus 'total libration': l = -1.23 deg, b = +4.20 deg")
    r = subpoints('1992-04-12T00:00:00', scale='tt')
    print(f"  sub-Earth (our libration l,b): lon={r['subearth'][0]:.3f}  "
          f"lat={r['subearth'][1]:.3f}")
