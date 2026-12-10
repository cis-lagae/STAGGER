"""
Stagger input namelist of the new model: a copy of the reference input.txt with the
model-specific values replaced. Commented lines (starting with '!') are left untouched.
"""
import re


def _set(text, key, value):
    pat = re.compile(rf'^(?!\s*!)(\s*(?:&\w+\s+)?{key}\s*=\s*)([^\s!/]+)', re.M | re.I)
    text, n = pat.subn(lambda m: m.group(1) + value, text)
    if n == 0:
        raise KeyError(f'{key} not found in the template namelist')
    return text


def _comment_after(text, key, comment):
    """Insert a '!' comment line (same indentation) directly after the active `key = ...` line."""
    pat = re.compile(rf'^(?!\s*!)(\s*)((?:&\w+\s+)?){key}\s*=.*$', re.M | re.I)
    m = pat.search(text)
    if m is None:
        raise KeyError(f'{key} not found in the template namelist')
    indent = m.group(1) + ' ' * len(m.group(2))
    return text[:m.end()] + '\n' + indent + comment + text[m.end():]


def write_namelist(template, outname, values, after=None):
    """values: dict key -> already formatted string; after: dict key -> comment line ('! ...')."""
    text = open(template).read()
    for k, v in values.items():
        text = _set(text, k, v)
    for k, c in (after or {}).items():
        text = _comment_after(text, k, c)
    with open(outname, 'w') as f:
        f.write(text)
    return outname


def namelist_values(cfg, sx, sy, ny, rbot, ebot, t_ratio, ref_nml):
    """Values for the new model; time scales (tsnap, tscr, t_bdry) scaled by t_ratio."""
    base = cfg.new_sim + cfg.new_ver
    old = {k: float(re.search(rf'^(?!\s*!)\s*(?:&\w+\s+)?{k}\s*=\s*([^\s!/]+)',
                              open(ref_nml).read(), re.M | re.I).group(1))
           for k in ('tsnap', 'tscr', 't_bdry')}
    return {'iread': '0', 'iwrite': '0',
            'from': f"'{base}.scr'", 'file': f"'{base}.dat'",
            'mx': str(cfg.nx), 'my': str(ny), 'mz': str(cfg.nx),
            'sx': f'{sx:.6f}', 'sy': f'{sy:.6f}', 'sz': f'{sx:.6f}',
            'meshfile': f"'{base}.msh'",
            'rbot': f'{rbot:.2f}', 'ebot': f'{ebot:.2f}',
            'gy': f'{10**(cfg.new_logg - 4):.4f}',
            'tsnap': f"{old['tsnap'] * t_ratio:.4f}", 'tscr': f"{old['tscr'] * t_ratio:.4f}",
            't_bdry': f"{old['t_bdry'] * t_ratio:.4f}"}
