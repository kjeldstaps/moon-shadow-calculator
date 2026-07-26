"""
Independent audit of every formula in the Moon Shadow Calculator engine.
Cross-checks the from-scratch Meeus/IAU implementation against astropy
(independent code + JPL-derived ephemerides) and against known physical facts.
"""
import numpy as np, math
import meeus_moon as M
from astropy.coordinates import get_body, get_sun, solar_system_ephemeris, GCRS
from astropy.time import Time
import astropy.units as u
solar_system_ephemeris.set('builtin')
DEG = math.pi/180
rng = np.random.default_rng(2024)

def angsep_vec(a,b):
    a=a/np.linalg.norm(a); b=b/np.linalg.norm(b)
    return math.degrees(math.acos(max(-1,min(1,float(np.dot(a,b))))))

def meeus_sun_vec_j2000(jde):
    lon,dist=M.sun_position(jde)
    return np.array(M.ecl_vec_j2000(lon,0.0,dist,jde)), dist
def meeus_moon_vec_j2000(jde):
    lon,lat,dist=M.moon_position(jde)
    return np.array(M.ecl_vec_j2000(lon,lat,dist,jde)), dist

# sample of dates spanning 1970-2035 (stresses precession)
times=[Time(t,format='jd',scale='utc') for t in rng.uniform(Time('1970-01-01').jd,Time('2035-01-01').jd,120)]

print("="*70)
print("1) SUN position: Meeus Ch.25 vs astropy  (direction & distance)")
ds=[];dd=[]
for t in times:
    jde=t.tt.jd
    mv,mdist=meeus_sun_vec_j2000(jde)
    av=get_body('sun',t).cartesian.xyz.to('km').value
    ds.append(angsep_vec(mv,av)); dd.append(abs(mdist-np.linalg.norm(av))/np.linalg.norm(av))
print(f"   max direction diff = {max(ds)*3600:.2f} arcsec ; max rel distance diff = {max(dd):.2e}")

print("2) MOON position: Meeus Ch.47 vs astropy  (direction & distance)")
ds=[];dd=[]
for t in times:
    jde=t.tt.jd
    mv,mdist=meeus_moon_vec_j2000(jde)
    av=get_body('moon',t).cartesian.xyz.to('km').value
    ds.append(angsep_vec(mv,av)); dd.append(abs(mdist-np.linalg.norm(av)))
print(f"   max direction diff = {max(ds)*3600:.2f} arcsec ; max distance diff = {max(dd):.1f} km")

print("3) LUNAR POLE: IAU model pole vs the ecliptic pole (should be ~1.5 deg apart, on ecliptic-pole side)")
# ecliptic north pole in J2000 equatorial:
eps=23.4392911*DEG
ecl_pole=np.array([0, -math.sin(eps), math.cos(eps)])
diffs=[]
for t in times[:20]:
    a0,d0,W=M.iau_moon_orientation(t.tt.jd)
    pole=np.array([math.cos(d0*DEG)*math.cos(a0*DEG),math.cos(d0*DEG)*math.sin(a0*DEG),math.sin(d0*DEG)])
    diffs.append(angsep_vec(pole,ecl_pole))
print(f"   lunar pole to ecliptic pole: {min(diffs):.3f} to {max(diffs):.3f} deg  (physical mean obliquity of lunar equator to ecliptic = 1.543 deg)")

print("4) ROTATION RATE: IAU W advance per day vs sidereal month")
a0,d0,W0=M.iau_moon_orientation(2451545.0)
a1,d1,W1=M.iau_moon_orientation(2451546.0)
rate=((W1-W0+180)%360-180)
print(f"   dW/dt = {rate:.6f} deg/day ; 360/27.321661 sidereal = {360/27.321661:.6f} deg/day")

print("5) SUB-EARTH LATITUDE (libration in lat): full pipeline vs pole-only geometry (astropy Earth dir)")
d5=[]
for t in times:
    jde=t.tt.jd
    r=M.subsolar_point(jde)  # gives subearth from full pipeline
    se_lat_full=r['subearth'][1]
    # independent: unit vector Moon->Earth from astropy, dot with IAU pole
    moon=get_body('moon',t).cartesian.xyz.to('km').value
    uE=-moon/np.linalg.norm(moon)
    a0,d0,W=M.iau_moon_orientation(jde)
    pole=np.array([math.cos(d0*DEG)*math.cos(a0*DEG),math.cos(d0*DEG)*math.sin(a0*DEG),math.sin(d0*DEG)])
    se_lat_geo=math.degrees(math.asin(max(-1,min(1,float(np.dot(uE,pole))))))
    d5.append(abs(se_lat_full-se_lat_geo))
print(f"   max diff = {max(d5)*60:.3f} arcmin  (validates latitude libration via the pole alone)")

print("6) LIBRATION range over sample (optical+physical). Known limits ~ +-7.9 lon, +-6.9 lat")
lons=[];lats=[]
for t in times:
    r=M.subsolar_point(t.tt.jd); lons.append(r['subearth'][0]); lats.append(r['subearth'][1])
print(f"   sub-Earth lon range {min(lons):+.2f}..{max(lons):+.2f} ; lat range {min(lats):+.2f}..{max(lats):+.2f}")

print("7) MEEUS worked example 1992-04-12 00:00 TD : libration l=-1.23, b=+4.20, and check")
r=M.subsolar_point(Time('1992-04-12T00:00:00',scale='tt').tt.jd)
print(f"   sub-Earth (our l,b) = {r['subearth'][0]:+.3f}, {r['subearth'][1]:+.3f}")

print("8) SUB-SOLAR full pipeline (Meeus+IAU) vs astropy-truth (astropy pos + same IAU) over 3000 dates")
import subsolar_truth as truth
mx=0;rms=0;n=3000
for _ in range(n):
    t=Time(rng.uniform(Time('1969-01-01').jd,Time('2035-01-01').jd),format='jd',scale='utc')
    tr=truth.subpoints(t.isot,'utc'); me=M.subsolar_point(t.tt.jd)
    def sep(l1,b1,l2,b2):
        return math.degrees(math.acos(max(-1,min(1,math.sin(b1*DEG)*math.sin(b2*DEG)+math.cos(b1*DEG)*math.cos(b2*DEG)*math.cos((l1-l2)*DEG)))))
    e=sep(*tr['subsolar'],*me['subsolar']); mx=max(mx,e); rms+=e*e
print(f"   max = {mx*60:.3f} arcmin = {mx*30.3:.3f} km ; RMS = {math.sqrt(rms/n)*30.3:.3f} km")

print("9) PHASE-ANGLE identity: sep(subsolar,subearth) == Sun-Moon-Earth angle (orthonormality check)")
mxp=0
for _ in range(200):
    t=Time(rng.uniform(Time('2000-01-01').jd,Time('2030-01-01').jd),format='jd',scale='utc')
    r=truth.subpoints(t.isot,'utc'); mxp=max(mxp,abs(r['phase']-r['subsep']))
print(f"   max |phase - subpoint_separation| = {mxp:.2e} deg")

print("10) SUB-SOLAR latitude bound (must be <= ~1.59 deg)")
la=[M.subsolar_point(t.tt.jd)['subsolar'][1] for t in times]
print(f"   sub-solar lat range {min(la):+.3f}..{max(la):+.3f} deg")

print("11) SHADOW geometry identity: ratio=cot(elev); ring angular radius=90-elev")
for elev in [5,14.54,33.69,60,85]:
    ratio=1/math.tan(elev*DEG); back=math.degrees(math.atan2(1,ratio))
    print(f"   elev {elev:6.2f} -> ratio {ratio:7.4f} -> arccot -> {back:6.2f} (round-trip)")

print("12) DELTA-T model vs published values (seconds)")
for y,known in [(1970,40.2),(1980,50.5),(1990,56.9),(2000,63.8),(2010,66.6),(2020,69.4)]:
    print(f"   {y}: model {M.__dict__.get('deltaT_stub',None) or ''}", end="")
    # meeus_moon has no deltaT; replicate the HTML model here:
    def dT(y):
        if 2005<=y<=2050: t=y-2000; return 62.92+0.32217*t+0.005589*t*t
        if 1986<=y<2005: t=y-2000; return 63.86+0.3345*t-0.060374*t*t+0.0017275*t**3+0.000651814*t**4+0.00002373599*t**5
        if 1961<=y<1986: t=y-1975; return 45.45+1.067*t-t*t/260-t**3/718
        return 69
    print(f"model {dT(y):.1f} vs published {known}")
