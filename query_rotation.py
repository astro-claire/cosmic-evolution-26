import numpy as np
import matplotlib.pyplot as plt
from astroquery.utils.tap.core import TapPlus

tap = TapPlus(url="https://tapvizier.cds.unistra.fr/TAPVizieR/tap")
rc = tap.launch_job("""
    SELECT Name, Rad, Vobs, e_Vobs, Vgas, Vdisk, Vbulge, SBdisk,SBbulge
    FROM "J/AJ/152/157/table2"
    WHERE Name IN ('NGC3198', 'NGC6503', 'NGC2403')
    ORDER BY Name, Rad
""").get_results()

lum = tap.launch_job("""
    SELECT Name, Dist, "L3.6", "e_L3.6"
    FROM "J/AJ/152/157/table1"
    WHERE Name IN ('NGC3198', 'NGC6503', 'NGC2403')
    ORDER BY Name
"""
).get_results()
print(lum)
fig, ax = plt.subplots(figsize=(8, 5))

colors = {"NGC3198": "#378ADD", "NGC6503": "#1D9E75", "NGC2403": "#D85A30"}

galaxy_names =  np.unique(rc['Name']) 

L = {} #this dictionary will contain all the galaxy luminosities indexed by their name, from the luminosity table that I queried.

for name in galaxy_names:
    # name = name["Name"]
    indices = np.where(rc["Name"]==name)[0]
    indices_lum = np.where(lum["Name"]==name)[0]

    # L    = {"NGC3198": 38.279, "NGC6503": 12.845, "NGC2403": 10.041}

    L[name] = lum['L3_6'][indices_lum]


    grp = rc[indices]
    r    = grp["Rad"]
    vobs = grp["Vobs"]
    verr = grp["e_Vobs"]

    # Baryonic velocity (quadrature sum)
    vbar = np.sqrt(grp["Vgas"]**2 + grp["Vdisk"]**2 + grp["Vbulge"]**2)

    ax.errorbar(r, vobs, yerr=verr, fmt="o", ms=4,
                color=colors[name], label=name)
    ax.plot(r, vbar, "--", color=colors[name], alpha=0.5,
            label=f"{name} baryonic")

    # Keplerian prediction anchored at innermost point
    G    = 0.0043          # kpc (km/s)^2 / M_sun
    M_L  = 1             # M_sun / L_sun  (3.6 µm)
    Mstar = M_L * L[name] * 1e9
    r_fine = np.linspace(r.min(), r.max(), 200)
    ax.plot(r_fine, np.sqrt(G * Mstar / (r_fine*1e3)), ":",
            color=colors[name], alpha=0.7)

ax.set_xlabel("Radius (kpc)")
ax.set_ylabel("Circular velocity (km/s)")
ax.set_title("SPARC rotation curves — observed vs. baryonic vs. Keplerian")
ax.legend(fontsize=8, ncol=2)
plt.axis([0,50,0,200])
plt.tight_layout()
plt.savefig("rotation_curves.png", dpi=150)
plt.show()