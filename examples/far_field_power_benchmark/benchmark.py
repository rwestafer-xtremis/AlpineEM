"""Check AlpineEM's spherical radiation integral against lossless dipole port power."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

ETA0 = 376.730313668
IMPEDANCE = 50.
FREQUENCIES_GHZ = np.array([5., 6., 7.])


def quadrature():
    mu, weights = np.polynomial.legendre.leggauss(6)
    phi = np.arange(0, 360, 45)
    angles = [(theta, azimuth) for theta in np.degrees(np.arccos(mu)) for azimuth in phi]
    return angles, np.repeat(weights * 2 * np.pi / len(phi), len(phi))


def make_deck(work, cells, steps, axis, spice):
    center = cells // 2 + 1
    angle_rows, _ = quadrature()
    # A normal-z sheet supports both the x and y antennas. Use a normal-x
    # sheet for the z antenna, whose in-plane coordinates are y and z.
    face = 'x' if axis == 'z' else 'z'
    vertical = axis in ('y', 'z')
    rows = [f'{cells},{cells},{cells}', '0.001,0.001,0.001', str(steps), '1', '8e9', '1',
            '0,0,0,0,0,0', 'none', 'antenna', '0.001,0' if not spice else '0,0',
            '0' if spice else '1', str(len(angle_rows)),
            f'{center},{center},{center}', *(f'{theta:.9g},{phi:g}' for theta, phi in angle_rows),
            'no', 'no', 'data.dat', '1', 'sheet', '1', '0', 'no', '0', '2']
    for arm in (center-12, center+1):
        pos = f'{center-1},{arm}' if vertical else f'{arm},{center-1}'
        rows.extend((face,'1',str(center),pos,'2,11' if vertical else '11,2'))
    anchor = (center,center-1,center-1) if axis == 'z' else (center-1,center-1,center)
    width = {'x':'2,2,0','y':'2,2,0','z':'0,2,2'}[axis]
    location = ','.join(map(str,anchor))
    if spice:
        rows.extend(('0','1','dipole.cir','basic',axis,location,width,'0','p','ih','cp',
                     '2','src','clock'))
        dt = .98e-3/(299792458*np.sqrt(3.))
        (work/'dipole.cir').write_text(
            'Thevenin source driving the lossless dipole\n'
            'ih 0 p PWL(0 0)\ncp p 0 1\nrsource src p 50\n'
            'bdrive src 0 V = 0.001 * exp(-0.5*((time-5e-10)/5e-11)^2)\n'
            'bclock clock 0 V = time*1e12\n'
            f'.tran {dt/4:.12g} {(steps+50)*dt:.12g} 0 {dt/2:.12g}\n.end\n')
    else:
        rows.extend(('1','basic',axis,str(IMPEDANCE),location,width,'0'))
    (work/'inputs.txt').write_text('\n'.join(rows)+'\n')


def analyze(path, fraction=1.0, spice=False):
    lines = path.read_text().splitlines()
    dt = float(lines[4].split('=')[1])
    steps = int(lines[5].split('=')[1])
    stop = int(steps * fraction)
    omega = 2j * np.pi * FREQUENCIES_GHZ[:, None] * 1e9

    def traces(label, offset):
        locations = [i+offset for i,line in enumerate(lines) if label in line]
        return np.column_stack([np.asarray(lines[start:start+stop],dtype=float)
                                for start in locations])

    if spice:
        terminal, source, time_ps = traces('recieved voltage at spice port',2).T
        times = time_ps*1e-12
        invalid = (times<=0)|(times>=(steps+2)*dt)|np.r_[False,np.diff(times)<=0]
        valid_count = int(np.flatnonzero(invalid)[0]) if invalid.any() else stop
        if stop-valid_count > 2:
            raise ValueError('Incomplete interior SPICE clock')
        stop = valid_count
        intervals = np.diff(times[:stop])
        weights = .5*np.r_[intervals[0],intervals[:-1]+intervals[1:],intervals[-1]]
        kernel = np.exp(-omega*times[:stop])*weights
        incident, voltage = kernel @ (source[:stop]/2), kernel @ terminal[:stop]
    else:
        kernel = np.exp(-omega*dt*np.arange(stop))*dt
        incident, = (kernel @ traces('incident voltage wave at port',1)).T
        voltage, = (kernel @ traces('recieved voltage at port',2)).T
    gamma = voltage / incident - 1
    accepted = 1 - abs(gamma)**2
    if np.any(accepted <= 0) or not np.isfinite(accepted).all():
        raise ValueError('Invalid accepted power for the lossless dipole')
    _, weights = quadrature()
    kernel = np.exp(-omega*dt*np.arange(stop))*dt
    theta = kernel @ traces('far field rE theta polarization',2)
    phi = kernel @ traces('far field rE phi polarization',2)
    if theta.shape[1] != len(weights) or phi.shape != theta.shape:
        raise ValueError('Incomplete spherical far-field record')
    per_sr = (abs(theta)**2 + abs(phi)**2) * (IMPEDANCE/ETA0) / abs(incident[:,None])**2
    radiated = per_sr @ weights
    return {'accepted_fraction':accepted.tolist(), 'radiated_fraction':radiated.tolist(),
            'radiated_over_accepted':(radiated/accepted).tolist(),
            'peak_sampled_directivity_dbi':(10*np.log10(4*np.pi*np.max(per_sr,axis=1)/radiated)).tolist()}


def run(solver, work, cells, steps, axis, spice):
    work.mkdir(parents=True)
    make_deck(work,cells,steps,axis,spice)
    with (work/'run.log').open('w') as log:
        subprocess.run([str(solver.resolve()),'inputs.txt'],cwd=work,stdout=log,
                       stderr=subprocess.STDOUT,check=True)
    return {'axis':axis,'cells_per_side':cells,'steps':steps,'spice':spice,
            'frequency_ghz':FREQUENCIES_GHZ.tolist(),
            'full':analyze(work/'data.dat',spice=spice),'first_80_percent':analyze(work/'data.dat',.8,spice)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver',type=Path)
    parser.add_argument('work',type=Path)
    parser.add_argument('--cells',type=int,default=52)
    parser.add_argument('--steps',type=int,default=1800)
    parser.add_argument('--axis',choices='xyz',default='y')
    parser.add_argument('--spice',action='store_true',help='use a 50 Ω Thevenin source via ngspice')
    parser.add_argument('--require-closure',type=float,metavar='FRACTION',
                        help='maximum allowed fractional error relative to accepted power')
    args = parser.parse_args()
    if args.cells < 50 or args.steps < 1:
        parser.error('use at least 50 cells per side and a positive step count')
    if args.require_closure is not None and not 0 < args.require_closure < 1:
        parser.error('--require-closure must be between 0 and 1')
    result = run(args.solver,args.work,args.cells,args.steps,args.axis,args.spice)
    print(json.dumps(result,indent=2))
    if args.require_closure is not None:
        for window in ('full','first_80_percent'):
            closure = np.asarray(result[window]['radiated_over_accepted'])
            if np.any(abs(closure-1)>args.require_closure):
                parser.exit(1,f'{window}: radiated/accepted power outside tolerance\n')
