import numpy as np

#gravitational constant [A.U.^3/(kg*days^2)]
G = 6.6743*(10**(-11))
G = G*(86400**2)/((1.495978707*10**(11)))**3      

# mass of the Sun and Earth
M_sun = 1.988475*(10**(30))  
M_earth = 5.9722*(10**(24))     

# epoch of interest 01/01/2026 in [days] (Julian calendar)
t0 = 2461041.5    

# time interval between observations [hours]
dt = 24

# Earth's equatorial heliocentric position and velocity at epoch t_0
X = -1.742814809046553*(10**-1)
Y = 8.879250956505452*(10**-1)
Z = 3.848978511054997*(10**-1)
X_dot = -1.720454736873219*(10**-2)
Y_dot = -2.859525381549761*(10**-3)
Z_dot = -1.239497470659192*(10**-3)

# Earth's heliocentric distance at epoch t_0
R = np.sqrt(X**2 + Y**2 + Z**2)

# extracting data from the Cerberus data file
epochs = []
ra = []
dec = []

with open("c:/Users/patri/Documents/Python Scripts/ORBIT DETERMINATION/NEOs/IOD/CerberusData.txt", "r") as file:

    for line in file:
        values = line.split()
        epochs.append(float(values[0]))
        ra.append(float(values[1]))
        dec.append(float(values[2]))

# considering data for only the three epochs t0-dt,t0,t0+dt
i0 = epochs.index(t0) 
t = [epochs[i0-dt],epochs[i0],epochs[i0+dt]]
alpha = np.deg2rad([ra[i0-dt],ra[i0],ra[i0+dt]])
delta = np.deg2rad([dec[i0-dt],dec[i0],dec[i0+dt]])

# building the three line-of-sight vectors
for i in range(3):
    varrho = np.array(
                    [np.cos(alpha[i])*np.cos(delta[i]),
                    np.sin(alpha[i])*np.cos(delta[i]),
                    np.sin(delta[i])
                    ])
    if i == 0:
        varrho_1 = varrho
    elif i == 1:
        varrho_2 = varrho
    elif i == 2:
        varrho_3 = varrho

# converting dt from [hours] to [days] ([days] is the unit for time here)
dt = dt/24

# estimates of the line-of-sight derivatives at epoch t0 
varrho_dot_est = (varrho_3 - varrho_1)/(2*dt)
varrho_ddot_est = (varrho_3 - 2*varrho_2 + varrho_1)/(dt**2)

# building Laplace's system
a_1 = varrho_2[0]
a_2 = varrho_2[1]
a_3 = varrho_2[2]

b_1 = 2*varrho_dot_est[0]
b_2 = 2*varrho_dot_est[1]
b_3 = 2*varrho_dot_est[2]

c_1 = varrho_ddot_est[0]
c_2 = varrho_ddot_est[1]
c_3 = varrho_ddot_est[2]

d_1 = -G*M_sun*X
d_2 = -G*M_sun*Y
d_3 = -G*M_sun*Z

e_1 = G*(M_earth + M_sun)*X/(R**3)
e_2 = G*(M_earth + M_sun)*Y/(R**3)
e_3 = G*(M_earth + M_sun)*Z/(R**3)

c = R**2
d = 2*(a_1*X + a_2*Y + a_3*Z)

# solving Laplace's system
b2prime = b_1*(a_2/a_1) - b_2
c2prime = c_1*(a_2/a_1) - c_2
d2prime = d_1*(a_2/a_1) - d_2
e2prime = e_1*(a_2/a_1) - e_2

b3prime = b_1*(a_3/a_1) - b_3
c3prime = c_1*(a_3/a_1) - c_3
d3prime = d_1*(a_3/a_1) - d_3
e3prime = e_1*(a_3/a_1) - e_3

a = (d2prime*(b3prime/b2prime) - d3prime)/(c2prime*(b3prime/b2prime) - c3prime)
b = (e2prime*(b3prime/b2prime) - e3prime)/(c2prime*(b3prime/b2prime) - c3prime)

# building the 8-th degree polynomial and filtering its roots
poly = np.poly1d([1, 0, -(c + b**2 + b*d), 0, 0, -(2*a*b + a*d), 0, 0, -(a**2)])
roots = np.roots(poly)
roots = [r.real for r in roots if r.real > 0 and np.isclose(r.imag, 0)]


# multiple orbits can be produced
orbits = np.zeros((6,len(roots)))

for r in roots:

    # computing geocentric distance and velocity 
    rho = b + a/(r**3)    
    a_prime = (d2prime - a*c2prime)/b2prime
    b_prime = (e2prime - b*c2prime)/b2prime
    rho_dot = b_prime + a_prime/(r**3)

    # computing equatorial heliocentric position and velocity
    x = rho*varrho_2[0] + X
    y = rho*varrho_2[1] + Y
    z = rho*varrho_2[2] + Z

    x_dot = rho_dot*varrho_2[0] + rho*varrho_dot_est[0] + X_dot
    y_dot = rho_dot*varrho_2[1] + rho*varrho_dot_est[1] + Y_dot
    z_dot = rho_dot*varrho_2[2] + rho*varrho_dot_est[2] + Z_dot

    orbit = np.array([x,y,z,x_dot,y_dot,z_dot])
    k = roots.index(r)
    orbits[:,k] = orbit.T

print(orbits)


























