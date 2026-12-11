import sys, numpy as np
raw=open(sys.argv[1],'rb').read()
hdr={}; i=0
while True:
    card=raw[i:i+80].decode('ascii'); i+=80
    k=card[:8].strip()
    if k=='END': break
    if '=' in card[8:10]:
        v=card[10:].split('/')[0].strip().strip("'").strip()
        hdr[k]=v
hlen=((i+2879)//2880)*2880
n1,n2=int(hdr['NAXIS1']),int(hdr['NAXIS2']); bp=int(hdr['BITPIX'])
dt={-32:'>f4',-64:'>f8',16:'>i2',32:'>i4'}[bp]
d=np.frombuffer(raw[hlen:hlen+n1*n2*abs(bp)//8],dtype=dt).reshape(n2,n1).astype(float)
print({k:hdr.get(k) for k in ('CTYPE1','CTYPE2','CRPIX1','CRPIX2','CRVAL1','CRVAL2','CDELT1','CDELT2','CD1_1','CD2_2','BITPIX','NAXIS1','NAXIS2','EQUINOX')})
cd1=float(hdr.get('CDELT1',hdr.get('CD1_1'))); cd2=float(hdr.get('CDELT2',hdr.get('CD2_2')))
yy,xx=np.mgrid[:n2,:n1]
x=np.radians((xx+1-float(hdr['CRPIX1']))*cd1); y=np.radians((yy+1-float(hdr['CRPIX2']))*cd2)
a0=np.radians(float(hdr['CRVAL1'])); d0=np.radians(float(hdr['CRVAL2']))
rho=np.hypot(x,y); c=np.arctan(rho)
dec=np.arcsin(np.cos(c)*np.sin(d0)+np.where(rho>0,y*np.sin(c)*np.cos(d0)/np.where(rho>0,rho,1),0))
ra=a0+np.arctan2(x*np.sin(c),rho*np.cos(d0)*np.cos(c)-y*np.sin(d0)*np.sin(c))
ra0,de0=np.radians(290.2200),np.radians(37.7743)
sep=np.degrees(np.arccos(np.clip(np.sin(dec)*np.sin(de0)+np.cos(dec)*np.cos(de0)*np.cos(ra-ra0),-1,1)))*60
j=np.unravel_index(sep.argmin(),sep.shape); print("nearest pixel sep",sep[j],"value",d[j])
for R in (3,6,10,15,20,30,45,60):
    m=sep<=R
    if m.sum(): print(f"r<={R:3d}' n={m.sum():5d} mean {d[m].mean():.4f} min {d[m].min():.4f} max {d[m].max():.4f} sd {d[m].std():.4f}")
print("image RA range",np.degrees(ra.min()),np.degrees(ra.max()),"Dec",np.degrees(dec.min()),np.degrees(dec.max()))
