import os, sys
import numpy as np
import hnafhelper
import matplotlib.pyplot as plt

basedir = "./"
logname = "log_PC.log"

hnafhelper.parseLog(basedir + logname)
time, data = hnafhelper.loadData()

plt.plot(time, data["hill_window"])
plt.xlabel("Time (a.u.)")
plt.ylabel("DM elements")
plt.savefig(basedir + "DM_elements.png")
plt.clf()

plt.plot(time, data["hill_window"][:,0] - data["hill_window"][:,6])
plt.xlabel("Time (a.u.)")
plt.ylabel("D(t)")
plt.savefig(basedir + "DM_diff.png")
plt.clf()

plt.plot(time, np.sqrt(data["hill_window"][:,2]**2+data["hill_window"][:,3]**2))
plt.xlabel("Time (a.u.)")
plt.ylabel("Coherence")
plt.savefig(basedir + "DM_coh.png")
plt.clf()