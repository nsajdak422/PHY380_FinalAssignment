'''
Title: threebody.py
Author: Nathan Sajdak
Date: 10 December 2026
'''

import numpy as np
from matplotlib import pyplot as plt

#Static variables
G = 6.67430e-11  #m^3kg^-1s^-2
M_E = 5.9722e24  #kg
M_J = 1.8981e27  #kg
M_s = 1.9884e30  #kg
AU = 1.495978e11 #m
pi = np.pi

#Variable declarations
xE = [1]         #AU
yE = [0]         #AU
vE_x = 0         #AU/year
vE_y = 2*pi      #AU/year
xJ = [5.2]       #AU
yJ = [0]         #AU
vJ_x = 0         #AU/year
vJ_y = 2*pi * xJ[0] / 12    #AU/year
step = 0.001     #years
time = 12         #years
rE = [1]         #AU
rJ = [5.2]       #AU

#m/s^2 to AU/year^2 unit change constant
accelChange = (3.15576e7)**2 / AU   

#M_J = M_J * 10  #Jupiter mass change

t = np.arange(0, time + step, step)
for i in range(len(t) - 1):
    
    #Sun-Earth gravity vector (Earth side)
    F_sE = G * M_s * M_E / (AU * rE[i])**2      #N
    thetaE = np.arctan2(yE[i], xE[i])           #rad
    F_sE_x = -1 * F_sE * np.cos(thetaE)         #N
    F_sE_y = -1 * F_sE * np.sin(thetaE)         #N

    #Sun-Jupiter gravity vector (Jupiter side)
    F_sJ = G * M_s * M_J / (AU * rJ[i])**2      #N
    thetaJ = np.arctan2(yJ[i], xJ[i])           #rad   
    F_sJ_x = -1 * F_sJ * np.cos(thetaJ)         #N
    F_sJ_y = -1 * F_sJ * np.sin(thetaJ)         #N
    
    #Earth-Jupiter gravity vector (Earth side)
    r_EJ = np.sqrt((xE[i] - xJ[i])**2 + (yE[i] - yJ[i])**2) * AU      #m
    F_EJ_x = -1 * G * M_J * M_E * (xE[i] - xJ[i]) * AU / r_EJ**3      #N
    F_EJ_y = -1 * G * M_J * M_E * (yE[i] - yJ[i]) * AU / r_EJ**3      #N
    
    
    #Acceleration vectors
    aE_x = (F_sE_x + F_EJ_x) / M_E * accelChange    #AU/y^2
    aE_y = (F_sE_y + F_EJ_y) / M_E * accelChange    #AU/y^2
    aJ_x = (F_sJ_x - F_EJ_x) / M_J * accelChange    #AU/y^2
    aJ_y = (F_sJ_y - F_EJ_y) / M_J * accelChange    #AU/y^2
    
    
    #Euler-Cromer method (Earth)
    vE_x = vE_x + aE_x * step           #AU/y
    vE_y = vE_y + aE_y * step           #AU/y
    xE.append(xE[i] + vE_x * step)      #AU x
    yE.append(yE[i] + vE_y * step)      #AU y
    
    #Euler-Cromer method (Earth)
    vJ_x = vJ_x + aJ_x * step           #AU/y
    vJ_y = vJ_y + aJ_y * step           #AU/y
    xJ.append(xJ[i] + vJ_x * step)      #AU x
    yJ.append(yJ[i] + vJ_y * step)      #AU y


    #Orbital radius check
    rE.append(np.sqrt(xE[-1]**2 + yE[-1]**2))
    rJ.append(np.sqrt(xJ[-1]**2 + yJ[-1]**2))


#plot
plt.figure(figsize=(8,8))
plt.plot(xE,yE, lw=0.9, label="Earth Orbit")
plt.plot(xJ,yJ, lw=0.9, label="Jupiter Orbit")
plt.xlabel('x (AU)')
plt.ylabel('y (AU)')
plt.title(f'Earth Orbital Trajectory (Euler-Cromer method, {time} yr Period, {step} yr Steps)')
#Markers for display 
plt.scatter([xE[0]], [yE[0]], color="tab:green", s=35, zorder=4, label="Start (1 AU, 0)")
plt.scatter([xJ[0]], [yJ[0]], color="tab:purple", s=35, zorder=4, label="Start (5.2 AU, 0)")
plt.scatter([0.0], [0.0], color="gold", edgecolor="darkorange", s=140, marker="*", zorder=5, label="Sun (origin)")
plt.gca().set_aspect("equal", adjustable="box")
plt.grid(True, lw=0.4, alpha=0.5)
plt.legend(loc="upper right", fontsize=10)
plt.show()


#Orbital radius check plot
plt.figure()
plt.plot(t, [p - 1 for p in rE], label="Earth Orbit")
plt.plot(t, [q - 5.2 for q in rJ], label="Jupiter Orbit")
plt.xlabel('time (yr)')
plt.ylabel('Orbital Radius Deviation (AU)')
plt.title('Orbital Radius Check (Euler-Cromer method)')
plt.legend(loc="lower right", fontsize=10)
plt.show()
