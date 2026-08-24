#GRAPHER CODE, RES, MACH, FORCE
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import re, os

MACHS      = ['M03', 'M05', 'M07']
MACH_VALS  = [0.3,   0.5,   0.7 ]
GRIDS      = ['coarse', 'medium', 'fine']
GRID_NI    = [51,       101,      201  ]
GRID_NJ    = [11,       21,       41  ]
GRID_PTS   = [51*11,    101*21,   201*41]

FORCES = {
    'M03': {
        'coarse': (-1.2490887249743746e-3, 0.68963670555442125),
        'medium': (-4.3230994592687033e-4, 0.68721152797528051),
        'fine'  : (-1.6339307460180516e-4, 0.68637244638465877)
    },
    'M05': {
        'coarse': (-3.5080060520597187e-3, 0.62016342908169675),
        'medium': (-1.1577294185833482e-3, 0.60574245446518371),
        'fine'  : (-4.0417756930903083e-4, 0.60046104282287727)
    },
    'M07': {
        'coarse': (-3.5482697414239081e-2, 0.55708855895533438),
        'medium': (-3.5324579222683519e-2, 0.54920705569968442),
        'fine'  : (-3.5135067749825187e-2, 0.54754205745177364)
    }
}

EQ_COLORS  = {'mass':   '#1f77b4',
              'x-mom':  '#ff7f0e',
              'y-mom':  '#2ca02c',
              'energy': '#d62728'}
EQ_STYLES  = {'mass': '-', 'x-mom': '--', 'y-mom': ':', 'energy': '-.'}
EQ_LABELS  = ['mass', 'x-mom', 'y-mom', 'energy']

COLORS  = {'coarse': '#1f77b4', 'medium': '#ff7f0e', 'fine': '#2ca02c'}
LSTYLES = {'coarse': '-',       'medium': '--',       'fine': ':'}

os.makedirs('figures', exist_ok=True)

def read_residuals(fname):
    iters, mass, xmom, ymom, ener = [], [], [], [], []
    with open(fname) as f:
        for line in f:
            line = line.strip()
            if line.startswith('#') or not line:
                continue
            parts = line.split()
            if len(parts) >= 5:
                try:
                    iters.append(int(parts[0]))
                    mass.append(float(parts[1]))
                    xmom.append(float(parts[2]))
                    ymom.append(float(parts[3]))
                    ener.append(float(parts[4]))
                except ValueError:
                    pass
    return np.array(iters), np.array(mass), np.array(xmom), np.array(ymom), np.array(ener)


def read_solution(fname):
    with open(fname) as f:
        lines = f.readlines()
    NCI = NCJ = None
    for line in lines:
        if 'I=' in line and 'J=' in line:
            mi = re.search(r'I=\s*(\d+)', line)
            mj = re.search(r'J=\s*(\d+)', line)
            if mi: NCI = int(mi.group(1))
            if mj: NCJ = int(mj.group(1))
            if NCI and NCJ: break
    data = []
    for line in lines:
        try:
            vals = [float(v) for v in line.strip().split()]
            if len(vals) == 3:
                data.append(vals)
        except:
            pass
    data = np.array(data)
    xc   = data[:,0].reshape((NCJ, NCI))
    yc   = data[:,1].reshape((NCJ, NCI))
    mach = data[:,2].reshape((NCJ, NCI))
    return xc, yc, mach, NCI, NCJ


def read_grid(fname):
    with open(fname) as f:
        lines = f.readlines()
    imax = jmax = None
    for line in lines:
        if 'I=' in line and 'J=' in line:
            mi = re.search(r'I=\s*(\d+)', line)
            mj = re.search(r'J=\s*(\d+)', line)
            if mi: imax = int(mi.group(1))
            if mj: jmax = int(mj.group(1))
            if imax and jmax: break
    pts = []
    for line in lines:
        try:
            vals = [float(v) for v in line.strip().split()]
            if len(vals) == 2:
                pts.append(vals)
        except:
            pass
    pts = np.array(pts)
    x = np.zeros((imax, jmax))
    y = np.zeros((imax, jmax))
    for j in range(jmax):
        for i in range(imax):
            x[i,j] = pts[j*imax+i, 0]
            y[i,j] = pts[j*imax+i, 1]
    return x, y, imax, jmax


def extrapolate_to_boundaries(xc, yc, mach, x, y, NCI, NCJ):
    x_p = np.zeros((NCJ+2, NCI+2))
    y_p = np.zeros((NCJ+2, NCI+2))
    m_p = np.zeros((NCJ+2, NCI+2))
    x_p[1:-1,1:-1] = xc;  y_p[1:-1,1:-1] = yc;  m_p[1:-1,1:-1] = mach
    x_p[0, 1:-1] = 0.5*(x[:-1,0]+x[1:,0]);   y_p[0, 1:-1] = 0.5*(y[:-1,0]+y[1:,0]);   m_p[0, 1:-1] = mach[0,:]
    x_p[-1,1:-1] = 0.5*(x[:-1,-1]+x[1:,-1]); y_p[-1,1:-1] = 0.5*(y[:-1,-1]+y[1:,-1]); m_p[-1,1:-1] = mach[-1,:]
    x_p[1:-1,0]  = 0.5*(x[0,:-1]+x[0,1:]);   y_p[1:-1,0]  = 0.5*(y[0,:-1]+y[0,1:]);   m_p[1:-1,0]  = mach[:,0]
    x_p[1:-1,-1] = 0.5*(x[-1,:-1]+x[-1,1:]); y_p[1:-1,-1] = 0.5*(y[-1,:-1]+y[-1,1:]); m_p[1:-1,-1] = mach[:,-1]
    x_p[0,0]   = x[0,0];   y_p[0,0]   = y[0,0];   m_p[0,0]   = mach[0,0]
    x_p[0,-1]  = x[-1,0];  y_p[0,-1]  = y[-1,0];  m_p[0,-1]  = mach[0,-1]
    x_p[-1,0]  = x[0,-1];  y_p[-1,0]  = y[0,-1];  m_p[-1,0]  = mach[-1,0]
    x_p[-1,-1] = x[-1,-1]; y_p[-1,-1] = y[-1,-1]; m_p[-1,-1] = mach[-1,-1]
    return x_p, y_p, m_p

print("Plotting residuals...")
for m_tag, m_val in zip(MACHS, MACH_VALS):
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5), sharey=False)
    fig.suptitle(f'Residual History — $M_\\infty = {m_val}$', fontsize=14)

    for ax, grid in zip(axes, GRIDS):
        fname = f'residuals_{m_tag}_{grid}.dat'
        ni    = GRID_NI[GRIDS.index(grid)]
        nj    = GRID_NJ[GRIDS.index(grid)]

        if not os.path.exists(fname):
            ax.set_title(f'{grid.capitalize()} ({ni}×{nj})\nNOT FOUND')
            continue

        iters, mass, xmom, ymom, ener = read_residuals(fname)

        for label, data in zip(EQ_LABELS, [mass, xmom, ymom, ener]):
            ax.semilogy(iters, data,
                        color=EQ_COLORS[label],
                        linestyle=EQ_STYLES[label],
                        linewidth=1.5,
                        label=label)

        ax.set_title(f'{grid.capitalize()} ({ni}×{nj})', fontsize=11)
        ax.set_xlabel('Iteration', fontsize=10)
        ax.set_ylabel('Residual', fontsize=10)
        ax.set_yscale('log')
        ax.legend(fontsize=9)
        ax.grid(True, which='both', alpha=0.3)

    plt.tight_layout()
    out = f'figures/fig_residuals_{m_tag}.png'
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved {out}")

print("Plotting forces...")
for m_tag, m_val in zip(MACHS, MACH_VALS):
    fx_vals = [FORCES[m_tag][g][0] for g in GRIDS]
    fy_vals = [FORCES[m_tag][g][1] for g in GRIDS]

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    for ax, forces, label in zip(axes, [fx_vals, fy_vals], ['$F_x$', '$F_y$']):
        ax.plot(GRID_PTS, forces, 'k-o', linewidth=1.5, markersize=7,
                markerfacecolor='steelblue', markeredgecolor='k')
        for pts, f, g in zip(GRID_PTS, forces, GRIDS):
            ax.annotate(g.capitalize(), (pts, f),
                        textcoords='offset points', xytext=(6, 4), fontsize=9)
        ax.set_xlabel('Number of grid nodes', fontsize=12)
        ax.set_ylabel(f'{label} force', fontsize=12)
        ax.set_title(f'{label} on lower bump — $M_\\infty = {m_val}$', fontsize=12)
        ax.grid(True, alpha=0.3)
        ax.ticklabel_format(style='sci', axis='y', scilimits=(-2,2))

    plt.tight_layout()
    out = f'figures/fig_forces_{m_tag}.png'
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved {out}")

print("Plotting Mach contours...")
grid_files = {'coarse': 'grid_coarse.dat',
              'medium': 'grid_medium.dat',
              'fine'  : 'grid_fine.dat'}

for m_tag, m_val in zip(MACHS, MACH_VALS):
    for grid in GRIDS:
        sol_fname  = f'solution_{m_tag}_{grid}.dat'
        grid_fname = grid_files[grid]

        if not os.path.exists(sol_fname):
            print(f"  WARNING: {sol_fname} not found, skipping")
            continue
        if not os.path.exists(grid_fname):
            print(f"  WARNING: {grid_fname} not found, skipping")
            continue

        xc, yc, mach, NCI, NCJ = read_solution(sol_fname)
        x, y, imax, jmax       = read_grid(grid_fname)
        x_p, y_p, m_p          = extrapolate_to_boundaries(xc, yc, mach, x, y, NCI, NCJ)

        m_min = min(MACH_VALS[MACHS.index(m_tag)]*0.7, m_p.min())
        m_max = m_p.max() * 1.02

        fig, ax = plt.subplots(figsize=(13, 4.5))
        cf = ax.contourf(x_p, y_p, m_p, levels=50, cmap='jet',
                         vmin=m_min, vmax=m_max)
        fig.colorbar(cf, ax=ax, label='Mach number', pad=0.02)
        cl = ax.contour(x_p, y_p, m_p, levels=12,
                        colors='k', linewidths=0.35, alpha=0.5)
        ax.clabel(cl, inline=True, fontsize=6, fmt='%.3f')

        ax.plot(x[:,0],  y[:,0],  'k-', linewidth=1.5)
        ax.plot(x[:,-1], y[:,-1], 'k-', linewidth=1.5)
        ax.plot(x[0,:],  y[0,:],  'k-', linewidth=1.5)
        ax.plot(x[-1,:], y[-1,:], 'k-', linewidth=1.5)

        ni, nj = GRID_NI[GRIDS.index(grid)], GRID_NJ[GRIDS.index(grid)]
        ax.set_xlabel('x', fontsize=12)
        ax.set_ylabel('y', fontsize=12)
        ax.set_title(f'Mach Contours — $M_\\infty={m_val}$, '
                     f'{grid.capitalize()} grid ({ni}×{nj})', fontsize=12)
        ax.set_aspect('equal')
        plt.tight_layout()

        out = f'figures/fig_mach_{m_tag}_{grid}.png'
        plt.savefig(out, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"  Saved {out}")

print("\nDone. All figures saved in ./figures/")
