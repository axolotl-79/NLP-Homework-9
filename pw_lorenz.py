import numpy as np 
import matplotlib.pyplot as plt
import scipy.stats as sc 
from scipy.optimize import fsolve

nu = 0.6

def hetero(gam):
    H = gam - 2*(gam-1)**(1-nu)
    return H

het = fsolve(hetero, [1.4])

gamma=1.8

def F(zeta, v=nu, w=gamma):
    F = w*(1 - np.abs(zeta)**v)-1
    return F

def Q(zeta):
    Q = F(zeta) - zeta 
    return Q

def f(zeta, v=nu, w=gamma):
    if zeta > 0:
        f = -w*v*zeta**(v-1)
    elif zeta < 0:
        f = w*v*(-zeta)**(v-1)
    elif zeta == 0:
        print("F' is undefined in zeta=0.")
        f = 0
    return f


fig, ax = plt.subplots(figsize=(7,7))


if 0 < gamma < 1:
    roots = [-1]
    roots_color = ['green']
    zeta_test = -0.25
elif gamma == 1:
    roots = [-1, 0]
    roots_color = ['green', 'red']
    zeta_test = 0.1
elif 1 < gamma <= het:
    roots = fsolve(Q, [-0.1, 0.1])
    roots = [-1, roots[0], roots[1]]
    roots_color = ['green', 'red', 'red']
    zeta_test = roots[1]*0.8
    ax.add_patch(plt.Rectangle((-1, -1), 1.0+roots[1], 1.0+roots[1],
                        facecolor='khaki', alpha=0.5,
                        edgecolor='teal', lw=1, label=r"bassin of attraction of stable fixed point"))
    ax.add_patch(plt.Rectangle((1, -1), -1.0-roots[1], 1.0+roots[1],
                        facecolor='khaki', alpha=0.5,
                        edgecolor='teal', lw=1))
    ax.add_patch(plt.Rectangle((roots[1], roots[1]), -2*roots[1], -2*roots[1],
                        facecolor='skyblue', alpha=0.5,
                        edgecolor='midnightblue', lw=1, label=r"transiant chaos region"))
elif het < gamma < 1/nu:
    roots = fsolve(Q, [-0.1, 0.1])
    roots = [-1, roots[0], roots[1]]
    roots_color = ['green', 'red', 'red']
    zeta_test = roots[1]*0.9
    ax.add_patch(plt.Rectangle((-1, -1), 1.0+roots[1], 1.0+roots[1],
                        facecolor='khaki', alpha=0.5,
                        edgecolor='teal', lw=1, label=r"bassin of attraction of stable fixed point"))
    ax.add_patch(plt.Rectangle((1, -1), -1.0-roots[1], 1.0+roots[1],
                        facecolor='khaki', alpha=0.5,
                        edgecolor='teal', lw=1))
    ax.add_patch(plt.Rectangle((1-gamma, 1-gamma), 2*(gamma-1), 2*(gamma-1),
                        facecolor='skyblue', alpha=0.5,
                        edgecolor='midnightblue', lw=1, label=r"chaotic region"))
elif (1/nu <= gamma):
    roots = fsolve(Q, [-1, 0.1])
    roots_color = ['red', 'red']
    zeta_test = roots[0]*0.5
    ax.add_patch(plt.Rectangle((1-gamma, 1-gamma), 2*(gamma-1), 2*(gamma-1),
                        facecolor='skyblue', alpha=0.5,
                        edgecolor='midnightblue', lw=1, label=r"chaotic region"))

zeta_traj = [zeta_test]
for i in range(0, 50):
    zeta_test = F(zeta_test)
    zeta_traj.append(zeta_test)
    zeta_traj.append(zeta_test)


z = np.linspace(-1,1,1001)

ax.plot(z, z, linestyle='--', lw=1, color='k', zorder=1.0)
ax.plot(z, F(z), zorder=1.1)
ax.plot(zeta_traj[:-1], zeta_traj[1:], lw=1, zorder=1.1, label='trajectory')

ax.scatter(roots, roots, c=roots_color, s=20, zorder=1.2)
ax.scatter(zeta_traj[0], zeta_traj[1], c='k', marker='x', s=25, zorder=1.2, label='start of trajectory')


ax.set_facecolor('lightgray')

ax.set_xlim(-1.05,1.05)
ax.set_ylim(-1.05,1.05)
ax.set_xlabel(r"$\zeta$")
ax.set_ylabel(r"$f\,(\zeta)$")
ax.set_title(r"Return map function for $\gamma=$" + str(gamma))
ax.legend(fontsize=9, loc=2)
plt.show()
