import numpy as np
import spiceypy as sp
import os

path = r"C:\Users\patri\Documents\Python Scripts\ORBIT DETERMINATION\NEOs\IOD"
sp.furnsh(os.path.join(path, "de440.bsp"))
sp.furnsh(os.path.join(path, "naif0012.tls"))

# astronomical unit [meters]
au_m = 1.495978707e11

# astronomical unit [kms]
au_km = 1.495978707e8

# day [seconds]
day = 86400

# universal gravitational constant [m^3/(kg*seconds**2)]
G = 6.6743e-11

# universal gravitational constant [A.U.^3/(kg*days**2)]
G = G*(day**2)/(au_m**3)

# mass of the Sun and Earth
M_sun = 1.988475e30  
M_earth = 5.9722e24

# gravitational parameters
mu_sun = G*M_sun
mu_earth = G*M_earth

# earth's ephemeris at epoch t_0

def earth_eph(t):
    earth_orb = sp.spkezr("EARTH", (t - sp.j2000())*day, "J2000", "NONE", "SUN")[0]
    r_earth = earth_orb[0:3]/au_km
    v_earth = earth_orb[3:6]*(day/au_km)
    earth_orb = np.hstack((r_earth,v_earth))
    return earth_orb

# date converter
def Cal2Jul(date):
    et = sp.str2et(date)
    jd = sp.j2000() + et/day
    return jd