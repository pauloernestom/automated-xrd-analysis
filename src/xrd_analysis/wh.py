"""Williamson–Hall uniform deformation model."""
import numpy as np
from scipy.optimize import curve_fit
from .core import pseudo_voigt, validate

def fit_reflections(x,y,guesses,half_window=.5):
    x,y=validate(x,y)
    rows=[]
    for g in guesses:
        mask=abs(x-g)<=half_window
        t,v=x[mask],y[mask]
        if len(t)<8:
            raise ValueError(f'Insufficient points near {g}')
        def model(t,c,h,w,e,b,m):
            return pseudo_voigt(t,c,h,w,e)+b+m*(t-g)
        step=min(np.diff(t))
        p,cov=curve_fit(model,t,v,p0=[t[np.argmax(v)],max(np.ptp(v),1),max(step*1.1,half_window/3),.5,min(v),0],bounds=([t[0],0,step,0,-np.inf,-np.inf],[t[-1],np.inf,2*half_window,1,np.inf,np.inf]),maxfev=20000)
        rows.append(dict(center=p[0],fwhm=p[2],eta=p[3],fwhm_se=np.sqrt(cov[2,2])))
    return rows

def williamson_hall(centers,fwhm,wavelength=1.5406,k=.94,instrument_fwhm=None,correction='gaussian'):
    """Angles/FWHM in degrees, wavelength in Å; size returned in nm.
    No instrumental correction unless explicitly supplied.
    """
    c,b=np.asarray(centers,float),np.asarray(fwhm,float)
    if c.ndim!=1 or c.shape!=b.shape or len(c)<3 or not np.all(np.isfinite([c,b])) or np.any((c<=0)|(c>=180)|(b<=0)) or wavelength<=0 or k<=0:
        raise ValueError('Invalid reflections or constants')
    if instrument_fwhm is not None:
        i=np.broadcast_to(np.asarray(instrument_fwhm,float),b.shape)
        if np.any(~np.isfinite(i)|(i<0)|(i>=b)):
            raise ValueError('Instrument widths must be smaller than observed widths')
        if correction=='gaussian': b=np.sqrt(b*b-i*i)
        elif correction=='lorentzian': b=b-i
        else: raise ValueError('Unknown correction')
    theta=np.deg2rad(c/2)
    x=4*np.sin(theta); y=np.deg2rad(b)*np.cos(theta)
    if np.ptp(x)==0: raise ValueError('Distinct reflections required')
    (strain,intercept),cov=np.polyfit(x,y,1,cov=True)
    pred=strain*x+intercept
    ss=np.sum((y-y.mean())**2)
    return dict(strain=float(strain),intercept=float(intercept),size_nm=float(k*wavelength/intercept/10) if intercept>0 else float('nan'),strain_se=float(np.sqrt(cov[0,0])),r2=float(1-np.sum((y-pred)**2)/ss) if ss>0 else float('nan'),x=x,y=y,predicted=pred,corrected=instrument_fwhm is not None)

def adjust_angles(angles,energy_kev,reference_wavelength=1.5406):
    if energy_kev<=0: raise ValueError('Positive energy required')
    s=np.sin(np.deg2rad(np.asarray(angles)/2))*(12.39841984/energy_kev)/reference_wavelength
    if np.any(abs(s)>1): raise ValueError('Reflection inaccessible at this energy')
    return 2*np.rad2deg(np.arcsin(s))
