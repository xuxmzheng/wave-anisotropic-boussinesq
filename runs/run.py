"""Prepare and run one case of runs.csv.

  python3 run.py NAME -np 4            write runs/NAME/ and run the solver there with 4 MPI processes
  python3 run.py NAME --prepare        only write the folder (then start ../../solver/boussinesq in it yourself, for example in a batch job)
  python3 run.py --list                names of all runs

A run that was stopped continues from its last checkpoint when it is started again. Afterwards
  python3 ../analysis/collect.py NAME  writes data/runs/NAME.npz, the file that the figure scripts read."""
import argparse, csv, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
SOLVER = os.path.join(HERE, '..', 'solver', 'boussinesq')
KEYS = ('nu', 'eta', 'epsilon', 'data_set', 'interchanged', 'N', 'dt_norms', 'dt_print', 'dt_measure', 'len_measure', 'K_measure')


def cases():
    return {r['name']: r for r in csv.DictReader(open(os.path.join(HERE, 'runs.csv')))}


def write(folder, r, dt, tmax):
    v = [(k, r[k]) for k in KEYS if r[k] != ''] + [('TMAX', tmax), ('dt', dt), ('restart', 'a')]
    with open(os.path.join(folder, 'input'), 'w') as f: f.write(''.join('%-10s //%s\n' % (x, k) for k, x in v))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('name', nargs='?'); p.add_argument('-np', type=int, default=4); p.add_argument('--prepare', action='store_true'); p.add_argument('--list', action='store_true')
    a = p.parse_args(); C = cases()
    if a.list or not a.name: print('\n'.join('%-60s %s' % (n, r['used_for']) for n, r in C.items())); sys.exit()
    r = C[a.name]; d = os.path.join(HERE, a.name); os.makedirs(d, exist_ok=True)
    for fn, k in (('measure_times', 'windows'), ('snap_times', 'snapshots')):
        if r[k]: open(os.path.join(d, fn), 'w').write('\n'.join(r[k].split()) + '\n')
    go = lambda: subprocess.run(['mpirun', '-np', str(a.np), os.path.abspath(SOLVER)], cwd=d, check=True)
    if r['dt_first'] and not os.path.exists(os.path.join(d, 'checkpoint')):          # a smaller time step for the first, fast part
        write(d, r, r['dt_first'], r['t_first'])
        if a.prepare: sys.exit('First run the solver with this input (t <= %s), then repeat this command for the rest.' % r['t_first'])
        go()
    write(d, r, r['dt'], r['TMAX'])
    if not a.prepare: go()
