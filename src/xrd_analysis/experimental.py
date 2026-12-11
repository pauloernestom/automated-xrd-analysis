"""Readers for laboratory and synchrotron diffraction exports."""
from pathlib import Path
import re
import numpy as np
from .core import validate

def read_pattern(path, frame=0):
    path = Path(path)
    if path.suffix.lower() in ('.h5', '.hdf5', '.nxs'):
        import h5py
        with h5py.File(path) as f:
            x = f['entry/data/two_theta'][:].squeeze()
            y = f['entry/data/data']
            y = y[frame,:,0] if y.ndim == 3 else y[frame,:] if y.ndim == 2 else y[:]
        return validate(x,y)
    s = path.read_text(encoding='utf-8-sig', errors='replace')
    col = 1
    if '[Scan points]' in s:
        s = s.split('[Scan points]',1)[1]
        col = 2
    elif '[Data]' in s:
        s = s.split('[Data]',1)[1]
    elif '# Data' in s:
        s = s.split('# Data',1)[1]
    rows = []
    for line in s.splitlines():
        fields = re.split(r'[,\s]+',line.strip().rstrip(','))
        try:
            vals = [float(v) for v in fields]
        except ValueError:
            continue
        if len(vals) >= col+1:
            rows.append((vals[0],vals[col]))
    if not rows:
        raise ValueError('No numeric diffraction rows found')
    return validate(*np.asarray(rows).T)

def read_area_ascii(path):
    """PANalytical ASCII map; return 2theta, gamma, counts, metadata."""
    header, body = Path(path).read_text().split('}',1)
    meta = dict(line.strip().split('=',1) for line in header.splitlines() if '=' in line)
    nx,ny = int(meta['SIZE_X']),int(meta['SIZE_Y'])
    rows = [np.asarray([float(v) for v in line.strip().rstrip(',').split(',')]) for line in body.splitlines() if line.strip()]
    image = np.stack(rows)
    if image.shape != (ny,nx):
        raise ValueError(f'Unexpected map shape {image.shape}; expected {(ny,nx)}')
    x = np.linspace(float(meta['SCAN_START_X']),float(meta['SCAN_END_X']),nx)
    y = np.linspace(float(meta['SCAN_START_Y']),float(meta['SCAN_END_Y']),ny)
    return x,y,image,meta

def integrate_area(path, gamma_range=None):
    x,g,z,meta = read_area_ascii(path)
    mask = np.ones(g.shape,dtype=bool) if gamma_range is None else (g>=gamma_range[0]) & (g<=gamma_range[1])
    if not mask.any():
        raise ValueError('Empty gamma selection')
    return x,z[mask].sum(axis=0)

def read_bitmap(path):
    """Display-only image, not calibrated diffraction counts."""
    from PIL import Image
    with Image.open(path) as im:
        return np.asarray(im).copy()
