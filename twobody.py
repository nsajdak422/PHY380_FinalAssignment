'''
Title: twobody.py
Author: Nathan Sajdak
Date: 10 December 2026
'''

import numpy as np
from matplotlib import pyplot as plt

#Static variables
G = 6.67430e-11  #m^3kg^-1s^-2
M_E = 5.9722e24  #kg
M_s = 1.9884e30  #kg
AU = 1.495978e11 #m
pi = np.pi

#Variable declarations
x = [1]         #AU
y = [0]         #AU
v_x = 0         #AU/year
v_y = 2*pi      #AU/year
step = 0.002    #years
time = 5        #years
radius = [1]    #AU


#m/s^2 to AU/year^2 unit change constant
accelChange = (3.15576e7)**2 / AU   


t = np.arange(0, time + step, step)
for i in range(len(t) - 1):
    #Gravity vector
    Fg = G * M_s * M_E / (AU * radius[i])**2     #N
    theta = np.arctan2(y[i], x[i])               #rad
    Fg_x = -1 * Fg * np.cos(theta)               #N
    Fg_y = -1 * Fg * np.sin(theta)               #N
    
    #Acceleration vector
    a_x = Fg_x / M_E * accelChange   #AU/y^2
    a_y = Fg_y / M_E * accelChange   #AU/y^2
    
    #Euler-Cromer method
    v_x = v_x + a_x * step           #AU/y
    v_y = v_y + a_y * step           #AU/y
    x.append(x[i] + v_x * step)      #AU x
    y.append(y[i] + v_y * step)      #AU y

    #Orbital radius check
    radius.append(np.sqrt(x[-1]**2 + y[-1]**2))


#plot
plt.figure(figsize=(8,8))
plt.plot(x,y, lw=0.9, label="Earth Orbit")
plt.xlabel('x (AU)')
plt.ylabel('y (AU)')
plt.title('Earth Orbital Trajectory (Euler-Cromer method, 5 yr Period, 0.002 yr Steps)')
#Markers for display 
plt.scatter([x[0]], [y[0]], color="tab:green", s=35, zorder=4, label="Start (1 AU, 0)")
plt.scatter([0.0], [0.0], color="gold", edgecolor="darkorange", s=140, marker="*", zorder=5, label="Sun (origin)")
plt.grid(True, lw=0.4, alpha=0.5)
plt.legend(loc="upper right", fontsize=8)
plt.show()

#Orbital radius check plot
plt.figure()
plt.plot(t, radius)
plt.xlabel('time (yr)')
plt.ylabel('Orbital Radius (AU)')
plt.title('Orbital Radius Check (Euler-Cromer method, 5 yr Period, 0.002 yr Steps)')
plt.show()