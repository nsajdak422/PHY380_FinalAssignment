'''
Title: fullthreebody.py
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
xs = [0]         #AU
ys = [0]         #AU
vs_x = 0         #AU/year
vs_y = 0         #AU/year
step = 0.001     #years
time = 400        #years
rEs = [1]        #AU
rJs = [5.2]      #AU
rsCM = [0]       #AU 

#m/s^2 to AU/yr^2 unit change constant
accelChange = (3.15576e7)**2 / AU   


#M_J = M_J * 1000  #Jupiter mass change
#step = step * 0.1 #Timestep change


#vs_y initial calculation, conservation of momentum
vs_y = -1 * (vE_y * M_E + vJ_y * M_J) / M_s    #AU/year

#Center of mass update
xCM = (xs[0] * M_s + xE[0] * M_E + xJ[0] * M_J) / (M_s + M_E + M_J)  #AU

#Body position update
xE[0] = xE[0] - xCM     #x Earth, AU
xJ[0] = xJ[0] - xCM     #x Jupiter, AU
xs[0] = xs[0] - xCM     #x Sun, AU

 
t = np.arange(0, time + step, step)
for i in range(len(t) - 1):
   
    #Orbital radius check
    rEs.append(np.sqrt((xE[i] - xs[i])**2 + (yE[i] - ys[i])**2))
    rJs.append(np.sqrt((xJ[i] - xs[i])**2 + (yJ[i] - ys[i])**2))
    rsCM.append(np.sqrt(xs[i]**2 + ys[i]**2))
    rEJ = np.sqrt((xE[i] - xJ[i])**2 + (yE[i] - yJ[i])**2)     #AU
    
    
    #Sun-Earth gravity vector (Earth side)
    F_sE_x = -1 *G * M_s * M_E * (xE[i] - xs[i]) * AU / (AU * rEs[-1])**3   #N
    F_sE_y = -1 * G * M_s * M_E * (yE[i] - ys[i]) * AU / (AU * rEs[-1])**3  #N

    #Sun-Jupiter gravity vector (Jupiter side)
    F_sJ_x = -1 * G * M_s * M_J * (xJ[i] - xs[i]) * AU / (AU * rJs[-1])**3  #N
    F_sJ_y = -1 * G * M_s * M_J * (yJ[i] - ys[i]) * AU / (AU * rJs[-1])**3  #N
    
    #Earth-Jupiter gravity vector (Earth side)
    F_EJ_x = -1 * G * M_J * M_E * (xE[i] - xJ[i]) * AU / (AU * rEJ)**3      #N
    F_EJ_y = -1 * G * M_J * M_E * (yE[i] - yJ[i]) * AU / (AU * rEJ)**3      #N
    
    
    #Acceleration vectors
    aE_x = (F_sE_x + F_EJ_x) / M_E * accelChange        #AU/y^2
    aE_y = (F_sE_y + F_EJ_y) / M_E * accelChange        #AU/y^2
    aJ_x = (F_sJ_x - F_EJ_x) / M_J * accelChange        #AU/y^2
    aJ_y = (F_sJ_y - F_EJ_y) / M_J * accelChange        #AU/y^2
    as_x = -1 * (F_sE_x + F_sJ_x) / M_s * accelChange   #AU/y^2
    as_y = -1 * (F_sE_y + F_sJ_y) / M_s * accelChange   #AU/y^2
    
    
    #Euler-Cromer method (Earth)
    vE_x = vE_x + aE_x * step           #AU/y
    vE_y = vE_y + aE_y * step           #AU/y
    xE.append(xE[i] + vE_x * step)      #AU x
    yE.append(yE[i] + vE_y * step)      #AU y
    
    #Euler-Cromer method (Jupiter)
    vJ_x = vJ_x + aJ_x * step           #AU/y
    vJ_y = vJ_y + aJ_y * step           #AU/y
    xJ.append(xJ[i] + vJ_x * step)      #AU x
    yJ.append(yJ[i] + vJ_y * step)      #AU y
    
    #Euler-Cromer method (Sun)
    vs_x = vs_x + as_x * step           #AU/y
    vs_y = vs_y + as_y * step           #AU/y
    xs.append(xs[i] + vs_x * step)      #AU x
    ys.append(ys[i] + vs_y * step)      #AU y


#All bodies orbit plot
plt.figure(figsize=(8,8))
plt.plot(xE, yE, lw=0.9, label="Earth Orbit")
plt.plot(xJ, yJ, lw=0.9, label="Jupiter Orbit")
plt.plot(xs, ys, lw=0.9, label="Sun Path")
plt.xlabel('x (AU)') 
plt.ylabel('y (AU)')
plt.title(f'Orbital Trajectory (Euler-Cromer method, {time} yr Period, {step} yr Steps)')
#Markers for display 
plt.scatter([xE[0]], [yE[0]], color="tab:green", s=35, zorder=4, label="Start (1 AU, 0)")
plt.scatter([xJ[0]], [yJ[0]], color="tab:purple", s=35, zorder=4, label="Start (5.2 AU, 0)")
plt.gca().set_aspect("equal", adjustable="box")
plt.grid(True, lw=0.4, alpha=0.5)
plt.legend(loc="upper right", fontsize=8)
plt.show()


#Sun orbit plot
plt.figure()
plt.plot(xs, ys, label='Sun Orbit')
plt.xlabel('x (AU)')
plt.ylabel('y (AU)')
plt.title(f'Sun Orbital Trajectory\n(Euler-Cromer method, {time} yr Period, {step} yr Steps)')
plt.scatter([0.0], [0.0], color="gold", s=140, marker="x", zorder=5, label="CM (origin)")
plt.gca().set_aspect("equal", adjustable="box")
plt.grid(True, lw=0.4, alpha=0.5)
plt.legend(loc="upper right", fontsize=8)
plt.show()


#Orbital radius check plot
plt.figure()
plt.plot(t, [p - 1 for p in rEs], label="Earth Orbit")
plt.plot(t, [q - 5.2 for q in rJs], label="Jupiter Orbit")
plt.plot(t, rsCM, label='Sun Orbit')
plt.xlabel('time (yr)')
plt.ylabel('Orbital Radius Deviation (AU)')
plt.title(f'Orbital Radius Check (Euler-Cromer method, {time} yr Period, {step} yr Steps)')
plt.legend(loc="lower right", fontsize=10)
plt.show()
