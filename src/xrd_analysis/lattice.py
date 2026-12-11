"""Read refined unit cell values and standard uncertainties from CIF."""
import re

def cif_number(value):
    m=re.fullmatch(r'([+-]?\d+(?:\.\d*)?)(?:\((\d+)\))?(?:[eE]([+-]?\d+))?',value.strip())
    if not m: raise ValueError(f'Invalid CIF number: {value}')
    v,u,e=m.groups()
    scale=10**int(e or 0)
    return float(v)*scale, int(u)*10**(-len(v.partition('.')[2]))*scale if u else None

def read_cell(path,block=None):
    from gemmi import cif
    doc=cif.read_file(str(path))
    b=doc.sole_block() if block is None else doc.find_block(block)
    if b is None: raise ValueError('CIF block not found')
    out={}
    for key in ('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma','volume'):
        tag='_cell_'+key
        value=b.find_value(tag)
        if value and value not in ('?','.'):
            out[key]=cif_number(value)
    return out
