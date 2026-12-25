#!/usr/bin/env python3
"""
Generate the C-interoperable shim of the OWL solvers for the Python interface by
parsing the solver types in src/solver/*/interface.f90. The shim is not part of
the repository: the build (ruby install.rb python=yes) runs this script when the
shim is missing or the types change. It can also be run by hand:

    python3 python/generate_shim.py <2 or 3> <output file>

The Fortran types remain the single source of truth for the parameters and their
defaults; the shim maps parameter names (strings) to type components.
"""

import os
import re
import sys

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Parameter names in doc/README.md, where they differ from the names of the components
parameter = {'pml': 'npml', 'free_surface': 'yn_free_surface', 'save_mesh': 'yn_save_mesh',
             'tieps': 'epsilon', 'tidel': 'delta', 'tigam': 'gamma',
             'tithe': 'theta', 'tiphi': 'phi', 'tieta': 'eta'}

# Components that only the inversion uses
skip = {'dir_adjoint', 'dir_working', 'cc_step_interval', 'energy_precond', 'reconstruct',
        'nc_mt', 'mt', 'stf', 'yn_update_medium', 'yn_update_source'}

# Gathers of the modeling -> names of the data components
gather = {'seis_p': 'p', 'seis_vx': 'x', 'seis_vy': 'y', 'seis_vz': 'z'}


def split_list(s):
    """Split a declaration list at the commas outside brackets and quotes."""
    items, depth, quoted, item = [], 0, False, ''
    for c in s:
        if c == "'":
            quoted = not quoted
        if not quoted:
            depth += (c in '([') - (c in ')]')
        if c == ',' and depth == 0 and not quoted:
            items.append(item)
            item = ''
        else:
            item += c
    return items + [item]


def parse_type(solver):
    """List of (component, kind, default) of a solver type. kind is one of: int, real,
    logical, string, list (1D array), model (array of the model size), gather."""
    path = os.path.join(root, 'src', 'solver', solver, 'interface.f90')
    with open(path) as f:
        m = re.search(r'type wave_solver_%s\n(.*?)\n *contains' % solver, f.read(), re.S)
    if m is None:
        sys.exit('%s: type wave_solver_%s not found' % (path, solver))
    components = []
    for line in m.group(1).split('\n'):
        line = line.split('!')[0].strip()
        if '::' not in line:
            continue
        spec, items = line.split('::', 1)
        spec = spec.strip()
        if spec.startswith('type('):
            kind = 'gather' if spec == 'type(su)' else 'geometry'
        elif 'dimension' in spec:
            kind = 'list' if spec.count(':') == 1 else 'model'
        else:
            kind = {'integer': 'int', 'real': 'real', 'logical': 'logical',
                    'character': 'string'}.get(re.split(r'\W', spec)[0])
        if kind is None:
            sys.exit('%s: cannot parse "%s"' % (path, line))
        for item in split_list(items):
            name, _, default = [s.strip() for s in item.partition('=')]
            default = {'.true.': '1', '.false.': '0'}.get(default, default.strip("'"))
            if name not in skip:
                components.append((name, kind, default))
    return components


def cases(components, code):
    """Cases of a select case block; code maps the kinds to the statements."""
    return '\n'.join("            case ('%s')\n                %s"
                     % (parameter.get(n, n), code[k].replace('NAME', n))
                     for n, k, _ in components if k in code)


def generate(dim):
    with open(os.path.join(root, 'python', 'shim_template.f90')) as f:
        common, template = f.read().split('!SOLVER_PART\n')
    solvers = ['%s_%dd' % (s, dim) for s in ('acoustic_iso', 'elastic_vhtiort', 'elastic_tti')]
    use, parts = [], []
    for s in solvers:
        c = parse_type(s)
        # The flags of the data components are set through data_name
        table = ['%s %s %s;' % (parameter.get(n, n), k, d) for n, k, d in c
                 if k not in ('gather', 'geometry') and not n.startswith('comp')]
        part = template.replace('SOLVER', s)
        part = part.replace('!TABLE', "            '" + "' &\n            //'".join(table) + "'")
        part = part.replace('!NUM_CASES', cases(c, {
            'int': 'p%NAME = nint(v)', 'real': 'p%NAME = real(v)', 'logical': 'p%NAME = v /= 0'}))
        part = part.replace('!STRING_CASES', cases(c, {'string': 'p%NAME = f_string(v)'}))
        part = part.replace('!ARRAY_CASES', cases(c, {
            'list': 'p%NAME = v(:, 1, 1)', 'model': 'p%NAME = v' + ('(:, :, 1)' if dim == 2 else '')}))
        part = part.replace('!GATHER_CASES', '\n'.join(
            "            case ('%s')\n                d = c_loc(p%%%s)" % (gather[n], n) for n, _, _ in c if n in gather))
        parts.append(part)
        use += ['    use %s' % s, '    use %s_vars, only: %s_dt => dt, %s_sgmtr => sgmtr' % (s, s, s)]
    return common.replace('!USE_SOLVERS', '\n'.join(use)) + '\n'.join(parts) + '\nend module\n'


if __name__ == '__main__':
    shim = generate(int(sys.argv[1]))
    with open(sys.argv[2], 'w') as f:
        f.write(shim)
