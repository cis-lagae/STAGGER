"""
Stagger input namelist of the new model: a copy of the reference input.txt with the
model-specific values replaced. Only the active part of each line (before the first '!') is
read or changed, so commented lines and trailing comments are left untouched. Works for both
namelist layouts: one key per line, or all keys of a group on one line (older runs).
"""
import re


def _key_re(key):
    """`key = value` as a whole word anywhere in a line; the value stops at space, '!', '/' or ','."""
    return re.compile(rf'(?<![\w%])({key}\s*=\s*)([^\s!/,]+)', re.I)


def _active(line):
    i = line.find('!')
    return (line, '') if i < 0 else (line[:i], line[i:])


def _find(text, key):
    """(line index, match in the active part of that line) of the first active `key = ...`, or None."""
    pat = _key_re(key)
    for i, line in enumerate(text.split('\n')):
        m = pat.search(_active(line)[0])
        if m:
            return i, m
    return None


def _get(text, key):
    found = _find(text, key)
    return None if found is None else found[1].group(2)


def _set(text, key, value):
    pat, n, lines = _key_re(key), 0, text.split('\n')
    for i, line in enumerate(lines):
        code, comment = _active(line)
        code, k = pat.subn(lambda m: m.group(1) + value, code)
        lines[i], n = code + comment, n + k
    if n == 0:
        raise KeyError(f'{key} not found in the template namelist')
    return '\n'.join(lines)


def _comment_after(text, key, comment):
    """Insert a '!' comment line directly after the line holding the active `key = ...`."""
    found = _find(text, key)
    if found is None:
        raise KeyError(f'{key} not found in the template namelist')
    i = found[0]
    lines = text.split('\n')
    m = re.match(r'(\s*)((?:&\w+\s+)?)', lines[i])
    indent = m.group(1) + ' ' * len(m.group(2))
    lines.insert(i + 1, indent + comment)
    return '\n'.join(lines)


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
    """Values for the new model; time scales (tsnap, tscr, t_bdry) scaled by t_ratio.
    tscr is optional (older namelists use nscr, a step count, which is left as is)."""
    base = cfg.new_sim + cfg.new_ver
    text = open(ref_nml).read()
    vals = {'iread': '0', 'iwrite': '0',
            'from': f"'{base}.scr'", 'file': f"'{base}.dat'",
            'mx': str(cfg.nx), 'my': str(ny), 'mz': str(cfg.nx),
            'sx': f'{sx:.6f}', 'sy': f'{sy:.6f}', 'sz': f'{sx:.6f}',
            'meshfile': f"'{base}.msh'",
            'rbot': f'{rbot:.2f}', 'ebot': f'{ebot:.2f}',
            'gy': f'{10**(cfg.new_logg - 4):#.6g}'}   # 6 significant figures (giants: gy ~ 0.03)
    for k in ('tsnap', 'tscr', 't_bdry'):
        old = _get(text, k)
        if old is None:
            if k == 'tscr':
                continue
            raise KeyError(f'{k} not found in the template namelist {ref_nml}')
        vals[k] = f'{float(old) * t_ratio:.4f}'
    return vals
