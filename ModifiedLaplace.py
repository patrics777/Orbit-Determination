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

# number of observations
n = 15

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

# considering data for only the n observation epochs
i0 = epochs.index(t0) 
t = np.zeros(n)
alpha = np.zeros(n)
delta = np.zeros(n)

for i in range(n):
    t[i] = epochs[i0 + (i - int(np.ceil(n/2)))*dt]
    alpha[i] = np.deg2rad(ra[i0 + (i - int(np.ceil(n/2)))*dt])
    delta[i] = np.deg2rad(dec[i0 + (i - int(np.ceil(n/2)))*dt])

# building the n line-of-sight vectors
xi = np.zeros(n)
eta = np.zeros(n)
zeta = np.zeros(n)

for i in range(n):
    xi[i] = np.cos(alpha[i])*np.cos(delta[i])
    eta[i] = np.sin(alpha[i])*np.cos(delta[i])
    zeta[i] = np.sin(delta[i])

# polynomial fitting procedure
p = 3
x = t - t0

fit_coefficients = np.polyfit(x,xi,p)
fit_coefficients = np.flip(fit_coefficients)
xi0_est = fit_coefficients[0]
xi0_dot_est = fit_coefficients[1]
xi0_ddot_est = 2*fit_coefficients[2]

fit_coefficients = np.polyfit(x,eta,p)
fit_coefficients = np.flip(fit_coefficients)
eta0_est = fit_coefficients[0]
eta0_dot_est = fit_coefficients[1]
eta0_ddot_est = 2*fit_coefficients[2]

fit_coefficients = np.polyfit(x,zeta,p)
fit_coefficients = np.flip(fit_coefficients)
zeta0_est = fit_coefficients[0]
zeta0_dot_est = fit_coefficients[1]
zeta0_ddot_est = 2*fit_coefficients[2]

# building Laplace's system
a_1 = xi0_est
a_2 = eta0_est
a_3 = zeta0_est

b_1 = 2*xi0_dot_est
b_2 = 2*eta0_dot_est
b_3 = 2*zeta0_dot_est

c_1 = xi0_ddot_est
c_2 = eta0_ddot_est
c_3 = zeta0_ddot_est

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
    x = rho*xi0_est + X
    y = rho*eta0_est + Y
    z = rho*zeta0_est + Z

    x_dot = rho_dot*xi0_est + rho*xi0_dot_est + X_dot
    y_dot = rho_dot*eta0_est + rho*eta0_dot_est + Y_dot
    z_dot = rho_dot*zeta0_est + rho*zeta0_dot_est + Z_dot

    orbit = np.array([x,y,z,x_dot,y_dot,z_dot])
    k = roots.index(r)
    orbits[:,k] = orbit.T

print(orbits)
