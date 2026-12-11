import numpy as np
from scipy.ndimage import percentile_filter
from scipy.signal import find_peaks
from scipy.optimize import curve_fit


def load_pattern(path, delimiter=None, skiprows=0):
    a = np.loadtxt(path, delimiter=delimiter, skiprows=skiprows, ndmin=2)
    if a.shape[1] < 2:
        raise ValueError('Expected angle and intensity columns')
    return validate(a[:, 0], a[:, 1])


def validate(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.ndim != 1 or x.shape != y.shape or len(x) < 5 or not np.all(np.isfinite([x, y])) or np.any(np.diff(x) <= 0) or x[0] <= 0 or x[-1] >= 180:
        raise ValueError('Expected finite paired data with increasing 2theta in (0, 180) degrees')
    return x, y


def pseudo_voigt(x, center, height, fwhm, eta):
    z = 2 * (np.asarray(x) - center) / fwhm
    return height * ((1-eta)*np.exp(-np.log(2)*z*z) + eta/(1+z*z))


def d_spacing(two_theta, wavelength=1.5406):
    t = np.asarray(two_theta, float)
    if not np.isfinite(wavelength) or wavelength <= 0 or np.any(~np.isfinite(t) | (t <= 0) | (t >= 180)):
        raise ValueError('Invalid angle or wavelength')
    return wavelength / (2*np.sin(np.deg2rad(t/2)))


def synthetic_pattern(seed=42):
    x = np.linspace(10, 50, 2001)
    truth = [(14.1, 800, .24, .35), (28.4, 1200, .32, .55), (40.5, 500, .28, .45)]
    y = 35 + .4*x + sum(pseudo_voigt(x, *p) for p in truth)
    return x, y + np.random.default_rng(seed).normal(0, 2, x.size), truth


def analyze(x, y, prominence=50, half_window=1.0, wavelength=1.5406):
    x, y = validate(x, y)
    if prominence <= 0 or half_window <= 0:
        raise ValueError('Positive prominence and window required')
    baseline = percentile_filter(y, 20, size=101, mode='nearest')
    indices, _ = find_peaks(y-baseline, prominence=prominence)
    results = []
    for i in indices:
        mask = abs(x-x[i]) <= half_window
        xx, yy = x[mask], y[mask]
        if len(xx) < 8:
            continue
        origin = x[i]
        def model(t, center, height, width, eta, offset, slope):
            return pseudo_voigt(t, center, height, width, eta)+offset+slope*(t-origin)
        p, cov = curve_fit(model, xx, yy, p0=[origin, max(y[i]-baseline[i], 1), min(.2, half_window), .5, baseline[i], 0], bounds=([xx[0],0,np.min(np.diff(xx)),0,-np.inf,-np.inf],[xx[-1],np.inf,2*half_window,1,np.inf,np.inf]), maxfev=10000)
        results.append(dict(center=float(p[0]), height=float(p[1]), fwhm=float(p[2]), eta=float(p[3]), center_se=float(np.sqrt(cov[0,0])), d=float(d_spacing(p[0], wavelength)), rmse=float(np.sqrt(np.mean((yy-model(xx,*p))**2)))))
    return results
