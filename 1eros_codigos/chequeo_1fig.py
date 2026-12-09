import pickle as pkl
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

data_dir = '1-gramas/output'
output_dir = 'figuras'
first_year = 1820
last_year = 2020
# money dinero argent soldi geld деньги 钱

bases = {"American" : 0, "British"  : 0, "German"  : 0, "French"  : 0, "Spanish"  : 0, "Italian"  : 0} # "COHA" : 0, 
orden = {'American' : 2, 'British' : 0, 'French' : -1, 'Spanish' : -1.8, 'German' : -3, 'Italian': -4} # 'COHA' : 4
palabras_panel1 = ["money", "lord", "information"]
idioma_panel1 = 'American'

for b in bases.keys():
    ruta = data_dir + f"/TIMELINE_{b}_3.pkl"
    with open(ruta, 'rb') as f:
        bases[b] = pkl.load(f)

# TIMELINE[noun] = [orig, y, s, freqrel, Trends, OscFilt]
data_panel1 = {}
for key, value in bases[idioma_panel1].items():
    if key in palabras_panel1:
        data_panel1[key] = value

fig_left = plt.figure(figsize=(5,10))
gs_left = fig_left.add_gridspec(2, hspace=0, height_ratios=[4, 1])
(ax_l1, ax_l2) = gs_left.subplots(sharex=True)

for p in palabras_panel1:
    ax_l1.plot(data_panel1[p][1], data_panel1[p][3]*10**4, label=f'{p}')
    ax_l1.plot(data_panel1[p][1], data_panel1[p][4]*10**4, color='black', alpha=0.5)
ax_l1.legend()
ax_l1.set_xlim(1820, 2020)
ax_l1.set_ylim(0, 7.5)
ax_l1.grid(alpha=0.2)
ax_l1.set_ylabel(r'Uso relativo $(\times 10^{-4})$')
ax_l1.set_yticks(np.arange(1,7))

for p in palabras_panel1:
    ax_l2.plot(data_panel1[p][1], data_panel1[p][5])
ax_l2.set_ylabel('Oscilaciones (u.a.)')
ax_l2.set_xlabel('Años')
ax_l2.grid(alpha=0.2)
ax_l2.set_yticks([])
plt.show()

fig_right, ax_r1 = plt.subplots(figsize=(5,10))
for b in bases.keys():
    ruta = data_dir + f"/Fourier_LPC_{b}.pkl"
    with open(ruta, 'rb') as f:
       LPC = pkl.load(f)

    per = 1/LPC['xLPC']
    LPC = LPC['yLPC'] + orden[b] 

    # per = 1/LPC['xFour']
    # LPC = LPC['yFour'] + orden[b]

    ax_r1.plot(per, LPC, label=f'{b}')
    ax_r1.grid(alpha=0.2)
    ax_r1.set_xticks([5, 6, 9, 12, 18, 30, 50])
    ax_r1.set_yticks([])
    ax_r1.set_xlabel('Periodo (Años)')
    ax_r1.set_xlim(5,50)
    ax_r1.set_ylim(-5,6)
    ax_r1.set_xscale('log')
plt.show()