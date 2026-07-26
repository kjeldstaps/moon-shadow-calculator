"""
Self-contained (no-ephemeris) computation of the Moon's selenographic
sub-solar point, using Meeus 'Astronomical Algorithms':
  - Ch 25  Sun position (low precision)
  - Ch 47  Moon position (main ELP terms)
  - precession to J2000 + IAU WGCCRE lunar orientation
This is a Python twin of the JavaScript that goes into the web tool, so the two
can be checked for parity and both checked against the astropy ground truth.
"""
import math

DEG = math.pi / 180.0

# ---- Meeus Table 47.A : longitude (sin) & distance (cos) --------------------
# (D, M, Mp, F, l_coeff[1e-6 deg], r_coeff[1e-3 km])
TAB_LR = [
 (0,0,1,0, 6288774,-20905355),(2,0,-1,0,1274027,-3699111),(2,0,0,0,658314,-2955968),
 (0,0,2,0,213618,-569925),(0,1,0,0,-185116,48888),(0,0,0,2,-114332,-3149),
 (2,0,-2,0,58793,246158),(2,-1,-1,0,57066,-152138),(2,0,1,0,53322,-170733),
 (2,-1,0,0,45758,-204586),(0,1,-1,0,-40923,-129620),(1,0,0,0,-34720,108743),
 (0,1,1,0,-30383,104755),(2,0,0,-2,15327,10321),(0,0,1,2,-12528,0),
 (0,0,1,-2,10980,79661),(4,0,-1,0,10675,-34782),(0,0,3,0,10034,-23210),
 (4,0,-2,0,8548,-21636),(2,1,-1,0,-7888,24208),(2,1,0,0,-6766,30824),
 (1,0,-1,0,-5163,-8379),(1,1,0,0,4987,-16675),(2,-1,1,0,4036,-12831),
 (2,0,2,0,3994,-10445),(4,0,0,0,3861,-11650),(2,0,-3,0,3665,14403),
 (0,1,-2,0,-2689,-7003),(2,0,-1,2,-2602,0),(2,-1,-2,0,2390,10056),
 (1,0,1,0,-2348,6322),(2,-2,0,0,2236,-9884),(0,1,2,0,-2120,5751),
 (0,2,0,0,-2069,0),(2,-2,-1,0,2048,-4950),(2,0,1,-2,-1773,4130),
 (2,0,0,2,-1595,0),(4,-1,-1,0,1215,-3958),(0,0,2,2,-1110,0),
 (3,0,-1,0,-892,3258),(2,1,1,0,-810,2616),(4,-1,-2,0,759,-1897),
 (0,2,-1,0,-713,-2117),(2,2,-1,0,-700,2354),(2,1,-2,0,691,0),
 (2,-1,0,-2,596,0),(4,0,1,0,549,-1423),(0,0,4,0,537,-1117),
 (4,-1,0,0,520,-1571),(1,0,-2,0,-487,-1739),(2,1,0,-2,-399,0),
 (0,0,2,-2,-381,-4421),(1,1,1,0,351,0),(3,0,-2,0,-340,0),
 (4,0,-3,0,330,0),(2,-1,2,0,327,0),(0,2,1,0,-323,1165),
 (1,1,-1,0,299,0),(2,0,3,0,294,0),(2,0,-1,-2,0,8752),
]

# ---- Meeus Table 47.B : latitude (sin) -------------------------------------
# (D, M, Mp, F, b_coeff[1e-6 deg])
TAB_B = [
 (0,0,0,1,5128122),(0,0,1,1,280602),(0,0,1,-1,277693),(2,0,0,-1,173237),
 (2,0,-1,1,55413),(2,0,-1,-1,46271),(2,0,0,1,32573),(0,0,2,1,17198),
 (2,0,1,-1,9266),(0,0,2,-1,8822),(2,-1,0,-1,8216),(2,0,-2,-1,4324),
 (2,0,1,1,4200),(2,1,0,-1,-3359),(2,-1,-1,1,2463),(2,-1,0,1,2211),
 (2,-1,-1,-1,2065),(0,1,-1,-1,-1870),(4,0,-1,-1,1828),(0,1,0,1,-1794),
 (0,0,0,3,-1749),(0,1,-1,1,-1565),(1,0,0,1,-1491),(0,1,1,1,-1475),
 (0,1,1,-1,-1410),(0,1,0,-1,-1344),(1,0,0,-1,-1335),(0,0,3,1,1107),
 (4,0,0,-1,1021),(4,0,-1,1,833),(0,0,1,-3,777),(4,0,-2,1,671),
 (2,0,0,-3,607),(2,0,2,-1,596),(2,-1,1,-1,491),(2,0,-2,1,-451),
 (0,0,3,-1,439),(2,0,2,1,422),(2,0,-3,-1,421),(2,1,-1,1,-366),
 (2,1,0,1,-351),(4,0,0,1,331),(2,-1,1,1,315),(2,-2,0,-1,302),
 (0,0,1,3,-283),(2,1,1,-1,-229),(1,1,0,-1,223),(1,1,0,1,223),
 (0,1,-2,-1,-220),(2,1,-1,-1,-220),(1,0,1,1,-185),(2,-1,-2,-1,181),
 (0,1,2,1,-177),(4,0,-2,-1,176),(4,-1,-1,-1,166),(1,0,1,-1,-164),
 (4,0,1,-1,132),(1,0,-1,-1,-119),(4,-1,0,-1,115),(2,-2,0,1,107),
]

def _poly(T, c):
    r = 0.0
    for i, k in enumerate(c):
        r += k * T**i
    return r

def moon_position(jde):
    """Apparent geocentric ecliptic (of date) longitude, latitude (deg) and
    distance (km) of the Moon."""
    T = (jde - 2451545.0) / 36525.0
    Lp = _poly(T, [218.3164477, 481267.88123421, -0.0015786, 1/538841.0, -1/65194000.0])
    D  = _poly(T, [297.8501921, 445267.1114034, -0.0018819, 1/545868.0, -1/113065000.0])
    M  = _poly(T, [357.5291092, 35999.0502909, -0.0001536, 1/24490000.0])
    Mp = _poly(T, [134.9633964, 477198.8675055, 0.0087414, 1/69699.0, -1/14712000.0])
    F  = _poly(T, [93.2720950, 483202.0175233, -0.0036539, -1/3526000.0, 1/863310000.0])
    A1 = 119.75 + 131.849 * T
    A2 = 53.09 + 479264.290 * T
    A3 = 313.45 + 481266.484 * T
    E = 1 - 0.002516 * T - 0.0000074 * T * T
    sl = sr = sb = 0.0
    for (d, m, mp, f, cl, cr) in TAB_LR:
        arg = (d * D + m * M + mp * Mp + f * F) * DEG
        ecorr = E ** abs(m)
        sl += cl * ecorr * math.sin(arg)
        sr += cr * ecorr * math.cos(arg)
    for (d, m, mp, f, cb) in TAB_B:
        arg = (d * D + m * M + mp * Mp + f * F) * DEG
        ecorr = E ** abs(m)
        sb += cb * ecorr * math.sin(arg)
    sl += (3958 * math.sin(A1 * DEG) + 1962 * math.sin((Lp - F) * DEG)
           + 318 * math.sin(A2 * DEG))
    sb += (-2235 * math.sin(Lp * DEG) + 382 * math.sin(A3 * DEG)
           + 175 * math.sin((A1 - F) * DEG) + 175 * math.sin((A1 + F) * DEG)
           + 127 * math.sin((Lp - Mp) * DEG) - 115 * math.sin((Lp + Mp) * DEG))
    lon = Lp + sl / 1e6
    lat = sb / 1e6
    dist = 385000.56 + sr / 1000.0
    # nutation in longitude (leading terms) -> apparent longitude
    omega = 125.04452 - 1934.136261 * T
    dpsi = (-17.20 * math.sin(omega * DEG)
            - 1.32 * math.sin(2 * (280.4665 + 36000.7698 * T) * DEG)
            - 0.23 * math.sin(2 * (218.3165 + 481267.8813 * T) * DEG)
            + 0.21 * math.sin(2 * omega * DEG)) / 3600.0
    lon += dpsi
    return lon % 360.0, lat, dist

def sun_position(jde):
    """Apparent geocentric ecliptic (of date) longitude (deg) and distance (km)."""
    T = (jde - 2451545.0) / 36525.0
    L0 = 280.46646 + 36000.76983 * T + 0.0003032 * T * T
    M = 357.52911 + 35999.05029 * T - 0.0001537 * T * T
    e = 0.016708634 - 0.000042037 * T - 0.0000001267 * T * T
    Mr = M * DEG
    C = ((1.914602 - 0.004817 * T - 0.000014 * T * T) * math.sin(Mr)
         + (0.019993 - 0.000101 * T) * math.sin(2 * Mr)
         + 0.000289 * math.sin(3 * Mr))
    true_lon = L0 + C
    nu = M + C
    R = 1.000001018 * (1 - e * e) / (1 + e * math.cos(nu * DEG))  # AU
    omega = 125.04 - 1934.136 * T
    app_lon = true_lon - 0.00569 - 0.00478 * math.sin(omega * DEG)
    return app_lon % 360.0, R * 149597870.7

def ecl_to_eq_j2000(lon_date, lat, jde):
    """Ecliptic-of-date (lon,lat in deg) -> J2000 equatorial unit vector.
    Precess longitude back to J2000 ecliptic, then rotate by mean obliquity J2000."""
    T = (jde - 2451545.0) / 36525.0
    # general precession in ecliptic longitude, arcsec (Meeus 21)
    p = (5028.796195 * T + 1.1054348 * T * T) / 3600.0  # deg
    lon2000 = lon_date - p
    eps0 = 23.4392911  # J2000 mean obliquity, deg
    lam = lon2000 * DEG
    bet = lat * DEG
    e = eps0 * DEG
    x = math.cos(bet) * math.cos(lam)
    y = math.cos(e) * math.cos(bet) * math.sin(lam) - math.sin(e) * math.sin(bet)
    z = math.sin(e) * math.cos(bet) * math.sin(lam) + math.cos(e) * math.sin(bet)
    return x, y, z

def ecl_vec_j2000(lon_date, lat, dist, jde):
    ux, uy, uz = ecl_to_eq_j2000(lon_date, lat, jde)
    return dist * ux, dist * uy, dist * uz

# ---- IAU lunar orientation (same as ground-truth engine) -------------------
def iau_moon_orientation(jde):
    d = jde - 2451545.0
    T = d / 36525.0
    Ecoef = {1:(125.045,-0.0529921),2:(250.089,-0.1059842),3:(260.008,13.0120009),
             4:(176.625,13.3407154),5:(357.529,0.9856003),6:(311.589,26.4057084),
             7:(134.963,13.0649930),8:(276.617,0.3287146),9:(34.226,1.7484877),
             10:(15.134,-0.1589763),11:(119.743,0.0036096),12:(239.961,0.1643573),
             13:(25.053,12.9590088)}
    s = {}; c = {}
    for k,(a,b) in Ecoef.items():
        v = (a + b*d) * DEG
        s[k] = math.sin(v); c[k] = math.cos(v)
    a0 = (269.9949 + 0.0031*T - 3.8787*s[1] - 0.1204*s[2] + 0.0700*s[3]
          - 0.0172*s[4] + 0.0072*s[6] - 0.0052*s[10] + 0.0043*s[13])
    d0 = (66.5392 + 0.0130*T + 1.5419*c[1] + 0.0239*c[2] - 0.0278*c[3]
          + 0.0068*c[4] - 0.0029*c[6] + 0.0009*c[7] + 0.0008*c[10] - 0.0009*c[13])
    W = (38.3213 + 13.17635815*d - 1.4e-12*d*d + 3.5610*s[1] + 0.1208*s[2]
         - 0.0642*s[3] + 0.0158*s[4] + 0.0252*s[5] - 0.0066*s[6] - 0.0047*s[7]
         - 0.0046*s[8] + 0.0028*s[9] + 0.0052*s[10] + 0.0040*s[11] + 0.0019*s[12]
         - 0.0044*s[13])
    return a0 % 360.0, d0, W % 360.0

def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def _dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def _norm(a):
    m = math.sqrt(_dot(a,a)); return (a[0]/m,a[1]/m,a[2]/m)

def body_fixed_lonlat(v, a0, d0, W):
    a0r,d0r,Wr = a0*DEG, d0*DEG, W*DEG
    pole = (math.cos(d0r)*math.cos(a0r), math.cos(d0r)*math.sin(a0r), math.sin(d0r))
    node = (-math.sin(a0r), math.cos(a0r), 0.0)
    east = _cross(pole, node)
    x_bf = _norm((math.cos(Wr)*node[0]+math.sin(Wr)*east[0],
                  math.cos(Wr)*node[1]+math.sin(Wr)*east[1],
                  math.cos(Wr)*node[2]+math.sin(Wr)*east[2]))
    z_bf = pole
    y_bf = _cross(z_bf, x_bf)
    xc,yc,zc = _dot(v,x_bf), _dot(v,y_bf), _dot(v,z_bf)
    lon = math.degrees(math.atan2(yc, xc))
    lat = math.degrees(math.atan2(zc, math.hypot(xc, yc)))
    if lon > 180: lon -= 360
    if lon <= -180: lon += 360
    return lon, lat

def subsolar_point(jde):
    mlon, mlat, mdist = moon_position(jde)
    slon, sdist = sun_position(jde)
    moon = ecl_vec_j2000(mlon, mlat, mdist, jde)
    sun = ecl_vec_j2000(slon, 0.0, sdist, jde)
    m2s = _norm((sun[0]-moon[0], sun[1]-moon[1], sun[2]-moon[2]))
    m2e = _norm((-moon[0], -moon[1], -moon[2]))
    a0,d0,W = iau_moon_orientation(jde)
    ss = body_fixed_lonlat(m2s, a0, d0, W)
    se = body_fixed_lonlat(m2e, a0, d0, W)
    phase = math.degrees(math.acos(max(-1,min(1,_dot(m2s,m2e)))))
    return dict(subsolar=ss, subearth=se, phase=phase,
                illum=(1+math.cos(phase*DEG))/2)

if __name__ == '__main__':
    def jd_from_iso(y,mo,d,h=0,mi=0,s=0):
        # Meeus JD (valid for Gregorian)
        if mo <= 2:
            y -= 1; mo += 12
        A = y // 100
        B = 2 - A + A // 4
        day = d + (h + mi/60 + s/3600)/24
        return int(365.25*(y+4716)) + int(30.6001*(mo+1)) + day + B - 1524.5
    jd = jd_from_iso(2026,7,22,0,0,0) + 69.2/86400.0  # UTC->TT approx
    print("2026-07-22 00:00 UTC:", subsolar_point(jd))
