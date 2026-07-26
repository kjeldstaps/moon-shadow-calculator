// Self-contained selenographic sub-solar point (Meeus Ch.25/47 + IAU orientation).
// Twin of meeus_moon.py; verified against astropy ground truth.
(function (root) {
  const DEG = Math.PI / 180;

  // Table 47.A : (D,M,Mp,F, l_coeff[1e-6 deg], r_coeff[1e-3 km])
  const TAB_LR = [
   [0,0,1,0,6288774,-20905355],[2,0,-1,0,1274027,-3699111],[2,0,0,0,658314,-2955968],
   [0,0,2,0,213618,-569925],[0,1,0,0,-185116,48888],[0,0,0,2,-114332,-3149],
   [2,0,-2,0,58793,246158],[2,-1,-1,0,57066,-152138],[2,0,1,0,53322,-170733],
   [2,-1,0,0,45758,-204586],[0,1,-1,0,-40923,-129620],[1,0,0,0,-34720,108743],
   [0,1,1,0,-30383,104755],[2,0,0,-2,15327,10321],[0,0,1,2,-12528,0],
   [0,0,1,-2,10980,79661],[4,0,-1,0,10675,-34782],[0,0,3,0,10034,-23210],
   [4,0,-2,0,8548,-21636],[2,1,-1,0,-7888,24208],[2,1,0,0,-6766,30824],
   [1,0,-1,0,-5163,-8379],[1,1,0,0,4987,-16675],[2,-1,1,0,4036,-12831],
   [2,0,2,0,3994,-10445],[4,0,0,0,3861,-11650],[2,0,-3,0,3665,14403],
   [0,1,-2,0,-2689,-7003],[2,0,-1,2,-2602,0],[2,-1,-2,0,2390,10056],
   [1,0,1,0,-2348,6322],[2,-2,0,0,2236,-9884],[0,1,2,0,-2120,5751],
   [0,2,0,0,-2069,0],[2,-2,-1,0,2048,-4950],[2,0,1,-2,-1773,4130],
   [2,0,0,2,-1595,0],[4,-1,-1,0,1215,-3958],[0,0,2,2,-1110,0],
   [3,0,-1,0,-892,3258],[2,1,1,0,-810,2616],[4,-1,-2,0,759,-1897],
   [0,2,-1,0,-713,-2117],[2,2,-1,0,-700,2354],[2,1,-2,0,691,0],
   [2,-1,0,-2,596,0],[4,0,1,0,549,-1423],[0,0,4,0,537,-1117],
   [4,-1,0,0,520,-1571],[1,0,-2,0,-487,-1739],[2,1,0,-2,-399,0],
   [0,0,2,-2,-381,-4421],[1,1,1,0,351,0],[3,0,-2,0,-340,0],
   [4,0,-3,0,330,0],[2,-1,2,0,327,0],[0,2,1,0,-323,1165],
   [1,1,-1,0,299,0],[2,0,3,0,294,0],[2,0,-1,-2,0,8752]
  ];
  // Table 47.B : (D,M,Mp,F, b_coeff[1e-6 deg])
  const TAB_B = [
   [0,0,0,1,5128122],[0,0,1,1,280602],[0,0,1,-1,277693],[2,0,0,-1,173237],
   [2,0,-1,1,55413],[2,0,-1,-1,46271],[2,0,0,1,32573],[0,0,2,1,17198],
   [2,0,1,-1,9266],[0,0,2,-1,8822],[2,-1,0,-1,8216],[2,0,-2,-1,4324],
   [2,0,1,1,4200],[2,1,0,-1,-3359],[2,-1,-1,1,2463],[2,-1,0,1,2211],
   [2,-1,-1,-1,2065],[0,1,-1,-1,-1870],[4,0,-1,-1,1828],[0,1,0,1,-1794],
   [0,0,0,3,-1749],[0,1,-1,1,-1565],[1,0,0,1,-1491],[0,1,1,1,-1475],
   [0,1,1,-1,-1410],[0,1,0,-1,-1344],[1,0,0,-1,-1335],[0,0,3,1,1107],
   [4,0,0,-1,1021],[4,0,-1,1,833],[0,0,1,-3,777],[4,0,-2,1,671],
   [2,0,0,-3,607],[2,0,2,-1,596],[2,-1,1,-1,491],[2,0,-2,1,-451],
   [0,0,3,-1,439],[2,0,2,1,422],[2,0,-3,-1,421],[2,1,-1,1,-366],
   [2,1,0,1,-351],[4,0,0,1,331],[2,-1,1,1,315],[2,-2,0,-1,302],
   [0,0,1,3,-283],[2,1,1,-1,-229],[1,1,0,-1,223],[1,1,0,1,223],
   [0,1,-2,-1,-220],[2,1,-1,-1,-220],[1,0,1,1,-185],[2,-1,-2,-1,181],
   [0,1,2,1,-177],[4,0,-2,-1,176],[4,-1,-1,-1,166],[1,0,1,-1,-164],
   [4,0,1,-1,132],[1,0,-1,-1,-119],[4,-1,0,-1,115],[2,-2,0,1,107]
  ];

  function poly(T, c){ let r=0; for(let i=0;i<c.length;i++) r+=c[i]*Math.pow(T,i); return r; }
  const norm360 = a => ((a%360)+360)%360;

  function moonPosition(jde){
    const T=(jde-2451545)/36525;
    const Lp=poly(T,[218.3164477,481267.88123421,-0.0015786,1/538841,-1/65194000]);
    const D =poly(T,[297.8501921,445267.1114034,-0.0018819,1/545868,-1/113065000]);
    const M =poly(T,[357.5291092,35999.0502909,-0.0001536,1/24490000]);
    const Mp=poly(T,[134.9633964,477198.8675055,0.0087414,1/69699,-1/14712000]);
    const F =poly(T,[93.2720950,483202.0175233,-0.0036539,-1/3526000,1/863310000]);
    const A1=119.75+131.849*T, A2=53.09+479264.290*T, A3=313.45+481266.484*T;
    const E=1-0.002516*T-0.0000074*T*T;
    let sl=0,sr=0,sb=0;
    for(const [d,m,mp,f,cl,cr] of TAB_LR){
      const arg=(d*D+m*M+mp*Mp+f*F)*DEG, ec=Math.pow(E,Math.abs(m));
      sl+=cl*ec*Math.sin(arg); sr+=cr*ec*Math.cos(arg);
    }
    for(const [d,m,mp,f,cb] of TAB_B){
      const arg=(d*D+m*M+mp*Mp+f*F)*DEG, ec=Math.pow(E,Math.abs(m));
      sb+=cb*ec*Math.sin(arg);
    }
    sl+=3958*Math.sin(A1*DEG)+1962*Math.sin((Lp-F)*DEG)+318*Math.sin(A2*DEG);
    sb+=-2235*Math.sin(Lp*DEG)+382*Math.sin(A3*DEG)+175*Math.sin((A1-F)*DEG)
        +175*Math.sin((A1+F)*DEG)+127*Math.sin((Lp-Mp)*DEG)-115*Math.sin((Lp+Mp)*DEG);
    let lon=Lp+sl/1e6; const lat=sb/1e6; const dist=385000.56+sr/1000;
    const omega=125.04452-1934.136261*T;
    const dpsi=(-17.20*Math.sin(omega*DEG)
      -1.32*Math.sin(2*(280.4665+36000.7698*T)*DEG)
      -0.23*Math.sin(2*(218.3165+481267.8813*T)*DEG)
      +0.21*Math.sin(2*omega*DEG))/3600;
    lon+=dpsi;
    return {lon:norm360(lon),lat,dist};
  }

  function sunPosition(jde){
    const T=(jde-2451545)/36525;
    const L0=280.46646+36000.76983*T+0.0003032*T*T;
    const M=357.52911+35999.05029*T-0.0001537*T*T;
    const e=0.016708634-0.000042037*T-0.0000001267*T*T;
    const Mr=M*DEG;
    const C=(1.914602-0.004817*T-0.000014*T*T)*Math.sin(Mr)
           +(0.019993-0.000101*T)*Math.sin(2*Mr)+0.000289*Math.sin(3*Mr);
    const trueLon=L0+C, nu=M+C;
    const R=1.000001018*(1-e*e)/(1+e*Math.cos(nu*DEG));
    const omega=125.04-1934.136*T;
    const appLon=trueLon-0.00569-0.00478*Math.sin(omega*DEG);
    return {lon:norm360(appLon),dist:R*149597870.7};
  }

  function eclToEqJ2000(lonDate,lat,jde){
    const T=(jde-2451545)/36525;
    const p=(5028.796195*T+1.1054348*T*T)/3600;
    const lon2000=(lonDate-p)*DEG, bet=lat*DEG, e=23.4392911*DEG;
    return [Math.cos(bet)*Math.cos(lon2000),
            Math.cos(e)*Math.cos(bet)*Math.sin(lon2000)-Math.sin(e)*Math.sin(bet),
            Math.sin(e)*Math.cos(bet)*Math.sin(lon2000)+Math.cos(e)*Math.sin(bet)];
  }
  function eclVecJ2000(lon,lat,dist,jde){
    const u=eclToEqJ2000(lon,lat,jde); return [dist*u[0],dist*u[1],dist*u[2]];
  }

  function iauMoonOrientation(jde){
    const d=jde-2451545, T=d/36525;
    const Ec={1:[125.045,-0.0529921],2:[250.089,-0.1059842],3:[260.008,13.0120009],
      4:[176.625,13.3407154],5:[357.529,0.9856003],6:[311.589,26.4057084],
      7:[134.963,13.0649930],8:[276.617,0.3287146],9:[34.226,1.7484877],
      10:[15.134,-0.1589763],11:[119.743,0.0036096],12:[239.961,0.1643573],
      13:[25.053,12.9590088]};
    const s={},c={};
    for(const k in Ec){const v=(Ec[k][0]+Ec[k][1]*d)*DEG; s[k]=Math.sin(v); c[k]=Math.cos(v);}
    const a0=269.9949+0.0031*T-3.8787*s[1]-0.1204*s[2]+0.0700*s[3]-0.0172*s[4]
      +0.0072*s[6]-0.0052*s[10]+0.0043*s[13];
    const d0=66.5392+0.0130*T+1.5419*c[1]+0.0239*c[2]-0.0278*c[3]+0.0068*c[4]
      -0.0029*c[6]+0.0009*c[7]+0.0008*c[10]-0.0009*c[13];
    const W=38.3213+13.17635815*d-1.4e-12*d*d+3.5610*s[1]+0.1208*s[2]-0.0642*s[3]
      +0.0158*s[4]+0.0252*s[5]-0.0066*s[6]-0.0047*s[7]-0.0046*s[8]+0.0028*s[9]
      +0.0052*s[10]+0.0040*s[11]+0.0019*s[12]-0.0044*s[13];
    return {a0:norm360(a0),d0,W:norm360(W)};
  }

  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const unit=a=>{const m=Math.hypot(a[0],a[1],a[2]);return [a[0]/m,a[1]/m,a[2]/m];};

  function bodyFixedLonLat(v,a0,d0,W){
    const a0r=a0*DEG,d0r=d0*DEG,Wr=W*DEG;
    const pole=[Math.cos(d0r)*Math.cos(a0r),Math.cos(d0r)*Math.sin(a0r),Math.sin(d0r)];
    const node=[-Math.sin(a0r),Math.cos(a0r),0];
    const east=cross(pole,node);
    const xbf=unit([Math.cos(Wr)*node[0]+Math.sin(Wr)*east[0],
                    Math.cos(Wr)*node[1]+Math.sin(Wr)*east[1],
                    Math.cos(Wr)*node[2]+Math.sin(Wr)*east[2]]);
    const zbf=pole, ybf=cross(zbf,xbf);
    const xc=dot(v,xbf),yc=dot(v,ybf),zc=dot(v,zbf);
    let lon=Math.atan2(yc,xc)/DEG;
    const lat=Math.atan2(zc,Math.hypot(xc,yc))/DEG;
    if(lon>180)lon-=360; if(lon<=-180)lon+=360;
    return {lon,lat};
  }

  function subsolarPoint(jde){
    const m=moonPosition(jde), s=sunPosition(jde);
    const moon=eclVecJ2000(m.lon,m.lat,m.dist,jde);
    const sun=eclVecJ2000(s.lon,0,s.dist,jde);
    const m2s=unit([sun[0]-moon[0],sun[1]-moon[1],sun[2]-moon[2]]);
    const m2e=unit([-moon[0],-moon[1],-moon[2]]);
    const o=iauMoonOrientation(jde);
    const ss=bodyFixedLonLat(m2s,o.a0,o.d0,o.W);
    const se=bodyFixedLonLat(m2e,o.a0,o.d0,o.W);
    const phase=Math.acos(Math.max(-1,Math.min(1,dot(m2s,m2e))))/DEG;
    return {subsolar:ss,subearth:se,phase,illum:(1+Math.cos(phase*DEG))/2};
  }

  // UTC calendar -> JD, then +deltaT -> JDE(TT)
  function jdFromUTC(y,mo,d,h,mi,s){
    if(mo<=2){y-=1;mo+=12;}
    const A=Math.floor(y/100), B=2-A+Math.floor(A/4);
    const day=d+(h+mi/60+s/3600)/24;
    return Math.floor(365.25*(y+4716))+Math.floor(30.6001*(mo+1))+day+B-1524.5;
  }
  // Simple deltaT model (seconds); good to a few s for 1990-2040
  function deltaTseconds(y){
    if(y>=2005&&y<=2050){const t=y-2000;return 62.92+0.32217*t+0.005589*t*t;}
    if(y>=1986&&y<2005){const t=y-2000;return 63.86+0.3345*t-0.060374*t*t
      +0.0017275*t*t*t+0.000651814*t*t*t*t+0.00002373599*t*t*t*t*t;}
    return 69; // fallback
  }

  root.MoonCore={subsolarPoint,moonPosition,sunPosition,iauMoonOrientation,
                 jdFromUTC,deltaTseconds,bodyFixedLonLat};
})(typeof module!=='undefined'?module.exports:(this.window=this.window||this,this));
