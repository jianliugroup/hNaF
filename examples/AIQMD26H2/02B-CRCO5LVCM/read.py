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

for i in range(3):
    plt.plot(time, data["hill_window"][:, 2*(i+i*3)], label=f"State {i}")
plt.xlabel("Time (a.u.)")
plt.ylabel("Population")
plt.legend()
plt.savefig(basedir + "populations.png")
plt.clf()

plt.plot(time, data["nuclear"])
plt.xlabel("Time (a.u.)")
plt.ylabel(r"Average $R_2$ (a.u.)")
plt.savefig(basedir + "nuclear.png")
plt.clf()