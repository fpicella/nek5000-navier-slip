#!/usr/bin/env python3
"""make_figures.py -- validation figures of the user's guide (doc/fig_*.pdf), redrawn from the
shipped tables of ../legendre2009/data: this work against the data of Legendre, Lauga & Magnaudet
(2009) digitised from their paper.  Needs NumPy, Matplotlib and a LaTeX installation with newtx."""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, '..', 'legendre2009', 'data')
plt.rcParams.update({
    'text.usetex': True,
    'text.latex.preamble': r'\usepackage{newtxtext}\usepackage{newtxmath}\usepackage{bm}',
    'font.family': 'serif', 'font.size': 9, 'axes.labelsize': 9, 'legend.fontsize': 7.5,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'axes.linewidth': 0.6,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'lines.linewidth': 1.0,
    'lines.markersize': 4, 'legend.frameon': False, 'legend.handlelength': 1.8,
    'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02})
W = 15.0/2.54                                  # text width of the guide, inches
REF = dict(mfc='none', mec='k', ls='none', marker='o', ms=6, mew=0.7)   # Legendre et al.
OURS = dict(color='k', marker='s', ms=2.2, mfc='k', lw=0.7)              # this work

def lab(ax, s):
    ax.text(-0.02, 1.03, r'\textit{(%s)}' % s, transform=ax.transAxes, ha='right', va='bottom')

def campaign():
    """Re, Kn, Cd of the runs of legendre_campaign.txt (first table)."""
    rows = []
    for l in open(os.path.join(D, 'legendre_campaign.txt')).readlines()[1:]:
        w = l.split()
        if len(w) < 6 or w[3] not in ('True', 'False'):
            if rows:
                break
            continue
        rows.append((float(w[0]), float(w[1]), float(w[4])))
    return np.array(rows)

# ---- figure 0: verification on the annulus (from ../verification/data) -----------------------
import glob
VD = os.path.join(HERE, '..', 'verification', 'data')
S = {os.path.basename(os.path.dirname(f)): np.atleast_2d(np.loadtxt(f))[0]
     for f in glob.glob(os.path.join(VD, '*', 'verif_summary.dat'))}
# columns: 0 case 1 N 2 nel 3 Kn 4 dt 5 nsteps 6 err_inf 7 err_L2 8 err_wall 9 relQ 10 res_navier 11 sigma 12 sigma_exact
fig, ax = plt.subplots(1, 3, figsize=(W, 0.42*W))
sty = {0.0: ('-o', 'k', r'no slip'), 0.1: ('--s', '0.3', r'$Kn=0.1$'), 1.0: ('-.^', '0.3', r'$Kn=1$'),
       10.0: (':v', '0.45', r'$Kn=10$'), -1.0: ('-D', '0.6', r'shear free')}
for kn, (m, c, t) in sty.items():
    z = np.array([S['p1_kn%g_N%d' % (kn, N)] for N in range(3, 14) if 'p1_kn%g_N%d' % (kn, N) in S])
    ax[0].semilogy(z[:, 1], z[:, 6], m, color=c, ms=3, mfc='none' if kn < 0 else c, label=t)
    ax[1].semilogy(z[:, 1], z[:, 9], m, color=c, ms=3, mfc='none' if kn < 0 else c)
z = np.array([S['p3_kn1_N%d' % N] for N in range(3, 14) if 'p3_kn1_N%d' % N in S])
ax[0].semilogy(z[:, 1], z[:, 6], '-x', color='k', ms=4, lw=0.6, label=r'Couette, $Kn=1$')
ax[1].semilogy(z[:, 1], z[:, 9], '-x', color='k', ms=4, lw=0.6)
for a in ax[:2]:
    a.set_xlabel(r'polynomial order $N$')
    a.set_xticks(range(3, 14, 2))
ax[0].set_ylabel(r'$\max|\bm{u}-\bm{u}_{\mathrm{exact}}|$')
ax[1].set_ylabel(r'relative error of force or torque')
for tag, m, c, t in (('bdf2oifs', '-o', 'k', r'BDF2 + OIFS'), ('bdf2', '--s', '0.4', r'BDF2'),
                     ('bdf3', '-^', 'k', r'BDF3')):
    z = np.array([S['t2_%s_dt%d' % (tag, j)] for j in range(6) if 't2_%s_dt%d' % (tag, j) in S])
    ax[2].loglog(z[:, 4], abs(z[:, 11]-z[:, 12])/z[:, 12], m, color=c, ms=3,
                 mfc='none' if tag == 'bdf2' else c, label=t)
dd = np.array([0.05, 0.0015625])
ax[2].loglog(dd, 2e-3*(dd/0.05)**2, ':', color='0.5', lw=0.8, label=r'slopes 2 and 3')
ax[2].loglog(dd, 6e-5*(dd/0.05)**3, ':', color='0.5', lw=0.8)
ax[2].set_xlabel(r'$\Delta t$')
ax[2].set_ylabel(r'relative error of the decay rate')
ax[2].set_ylim(1e-10, 3e-1)
ax[2].legend(loc='upper left', fontsize=6.5)
for i, a in enumerate(ax):
    lab(a, 'abc'[i])
h, l = ax[0].get_legend_handles_labels()
fig.tight_layout(w_pad=1.0, rect=(0, 0, 1, 0.86))
fig.legend(h, l, loc='upper center', ncol=3, fontsize=7, handlelength=2.4)
fig.savefig(os.path.join(HERE, 'fig_verif.pdf'))

# ---- figure 1: Re = 20 ----------------------------------------------------------------------
s = np.loadtxt(os.path.join(D, 're20_sweep.dat'))
f = np.loadtxt(os.path.join(D, 're20_sweep_fine.dat'))
L = np.loadtxt(os.path.join(D, 'legendre_fig2a_re20.dat'))
c0, ci = s[s[:, 0] == 0, 2][0], s[s[:, 0] < 0, 2][0]
k = s[:, 0] > 0
kf = f[:, 0] > 0
fig, ax = plt.subplots(1, 2, figsize=(W, 0.36*W))
a = ax[0]
a.semilogx(L[:, 0], L[:, 1], label=r'Legendre \textit{et al.} (2009)', **REF)
a.semilogx(s[k, 0], (s[k, 2]-ci)/(c0-ci), label=r'this work, 1040 elements', **OURS)
a.semilogx(f[kf, 0], (f[kf, 2]-ci)/(c0-ci), 'x', color='k', ms=6, mew=0.8, ls='none',
           label=r'this work, 1904 elements')
a.set_xlabel(r'$Kn=\lambda/a$')
a.set_ylabel(r'$C_d^*=(C_d-C_d^\infty)/(C_d^0-C_d^\infty)$')
a.set_ylim(0, 1.05)
a.legend(loc='lower left')
lab(a, 'a')
a = ax[1]
a.semilogx(s[k, 0], s[k, 2], '-s', color='k', ms=3)
a.semilogx(s[k, 0], s[k, 3], '--^', color='0.35', ms=3)
a.semilogx(s[k, 0], s[k, 4], ':v', color='0.35', ms=3)
for y, t in ((1.80, r'total $C_d$'), (1.12, r'pressure'), (0.46, r'viscous')):
    a.text(0.4, y, t, fontsize=8)
for v, t in ((c0, 'no slip'), (ci, 'shear free')):
    a.axhline(v, color='0.6', lw=0.6, ls='-.')
    a.text(0.0105, v+0.03, t, fontsize=7.5, color='0.3')
a.set_xlabel(r'$Kn=\lambda/a$')
a.set_ylabel(r'drag coefficient')
a.set_ylim(0.4, 2.2)
lab(a, 'b')
fig.tight_layout(w_pad=2)
fig.savefig(os.path.join(HERE, 'fig_re20.pdf'))

# ---- figure 2: normalised drag, Re = 50 to 800 ------------------------------------------------
C = campaign()
LA = np.loadtxt(os.path.join(D, 'legendre_fig2a_all.dat'))
RES = (20, 50, 100, 200, 500, 800)
fig, ax = plt.subplots(2, 3, figsize=(W, 0.55*W), sharey=True, sharex=True)
ax = ax.ravel()
for i, (a, re) in enumerate(zip(ax, RES)):
    r = C[C[:, 0] == re]
    c0, ci = r[r[:, 1] == 0, 2][0], r[r[:, 1] < 0, 2][0]
    r = r[r[:, 1] > 0]
    r = r[np.argsort(r[:, 1])]
    l = LA[LA[:, 0] == re]
    a.semilogx(l[:, 1], l[:, 2], **REF, label=r'Legendre \textit{et al.}')
    a.semilogx(r[:, 1], (r[:, 2]-ci)/(c0-ci), **OURS, label=r'this work')
    a.set_xlim(5e-3, 30)
    a.set_ylim(0, 1.05)
    a.set_xticks([1e-2, 1e-1, 1, 1e1])
    a.text(0.95, 0.93, r'$Re=%d$' % re, transform=a.transAxes, ha='right', va='top')
    if i >= 3:
        a.set_xlabel(r'$Kn=\lambda/a$')
    if i % 3 == 0:
        a.set_ylabel(r'$C_d^*$')
    lab(a, 'abcdef'[i])
h, l = ax[0].get_legend_handles_labels()
fig.tight_layout(w_pad=0.8, h_pad=0.8, rect=(0, 0, 1, 0.94))
fig.legend(h, [r'Legendre \textit{et al.} (2009)', l[1]], loc='upper center', ncol=2)
fig.savefig(os.path.join(HERE, 'fig_drag_all.pdf'))

# ---- figure 3: regime diagram ------------------------------------------------------------------
txt = open(os.path.join(D, 'legendre_campaign.txt')).read().split('\n')
sep, shed = [(6.28, 0.0)], [(46.74, 0.0, 0.0, 0.0)]
for l in txt:
    w = l.split()
    if 'Kn_sep =' in l and 'not plotted' not in l:
        sep.append((float(w[2]), float(w[5])))
    if 'Knc =' in l and 'bracket' in l:
        b = l.split('[')[1].split(']')[0].split(',')
        shed.append((float(w[2]), float(w[5]), float(b[0]), float(b[1])))
sep, shed = np.array(sep), np.array(shed)
ls_ = np.loadtxt(os.path.join(D, 'legendre_fig1_separation.dat'))
lv = np.loadtxt(os.path.join(D, 'legendre_fig1_shedding.dat'))
fig, a = plt.subplots(figsize=(0.62*W, 0.46*W))
a.semilogy(ls_[:, 0], ls_[:, 1], '-', color='0.45', lw=0.9, label=r'Legendre \textit{et al.}, separation')
a.semilogy(lv[:, 0], lv[:, 1], '--', color='0.45', lw=0.9, label=r'Legendre \textit{et al.}, vortex shedding')
a.semilogy(sep[:, 1], sep[:, 0], 's', mfc='none', mec='k', mew=0.8, ms=5, ls='none',
           label=r'this work, separation')
a.errorbar(shed[:, 1], shed[:, 0], xerr=[shed[:, 1]-shed[:, 2], shed[:, 3]-shed[:, 1]],
           fmt='^', color='k', ms=5, mfc='k', capsize=2, elinewidth=0.7, ls='none',
           label=r'this work, vortex shedding')
a.text(0.02, 1250, r'vortex shedding', fontsize=8)
a.text(1.0, 250, r'steady separated wake', fontsize=8)
a.text(0.4, 6.2, r'unseparated wake', fontsize=8)
a.set_xlim(0, 2.6)
a.set_ylim(4, 2000)
a.set_xlabel(r'$Kn=\lambda/a$')
a.set_ylabel(r'$Re$')
a.legend(loc='lower right', fontsize=7, bbox_to_anchor=(1.0, 0.04))
fig.savefig(os.path.join(HERE, 'fig_regimes.pdf'))
print('wrote fig_verif.pdf, fig_re20.pdf, fig_drag_all.pdf, fig_regimes.pdf in', HERE)
