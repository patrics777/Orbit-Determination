import numpy as np
import Constants as const  

def Laplace(obs_dates):

    # converting calendar dates into julian dates
    t_obs = []
    for date in obs_dates:
        julian_date = const.Cal2Jul(date)
        t_obs.append(julian_date)

    # target epoch
    t_0 = t_obs[1]

    # defining time intervals 
    dt_1 = t_obs[1] - t_obs[0]
    dt_2 = t_obs[2] - t_obs[1]
    
    # Earth's equatorial heliocentric position, velocity and distance at epoch t_0
    eph_earth = const.earth_eph(t_0)
    r_earth = eph_earth[0:3]
    v_earth = eph_earth[3:6]
    d_earth = np.linalg.norm(r_earth)

    # extracting data from the Cerberus data file
    epochs = []
    ra = []
    dec = []

    file_path = "c:/Users/patri/Documents/Python Scripts/ORBIT DETERMINATION/NEOs/IOD/CerberusData.txt"
    with open(file_path, "r") as file:

        for line in file:
            values = line.split()
            epochs.append(float(values[0]))
            ra.append(float(values[1]))
            dec.append(float(values[2]))

    # considering data for only the three epochs
    alpha = []
    delta = []

    for t in t_obs:
        i = epochs.index(t)
        alpha.append(np.deg2rad(ra[i]))
        delta.append(np.deg2rad(dec[i]))

    # building the three line-of-sight vectors

    for i in range(3):
        varrho = np.zeros(3)
        varrho[0] = np.cos(alpha[i])*np.cos(delta[i])
        varrho[1] = np.sin(alpha[i])*np.cos(delta[i])
        varrho[2] = np.sin(delta[i])

        if i == 0:
            varrho_1 = varrho
        elif i == 1:
            varrho_2 = varrho
        elif i == 2:
            varrho_3 = varrho

    # estimates of the line-of-sight derivatives at epoch t0 
    varrho0 = varrho_2
    varrho0dot_est = (dt_1/(dt_2*(dt_1+dt_2)))*(varrho_3 - varrho_2) - (dt_2/(dt_1*(dt_1+dt_2)))*(varrho_1 - varrho_2)
    varrho0ddot_est = (2/(dt_2*(dt_1+dt_2)))*(varrho_3 - varrho_2) + (2/(dt_1*(dt_1+dt_2)))*(varrho_1 - varrho_2)

    # building Laplace's system

    a = varrho0
    b = 2*varrho0dot_est
    c = varrho0ddot_est
    d = -const.mu_sun*r_earth
    e = ((const.mu_earth+const.mu_sun)/d_earth**3)*r_earth
    C = d_earth**2
    D = 2*np.dot(a,r_earth)

    # solving Laplace's system
    b2prime = b[0]*(a[1]/a[0]) - b[1]
    c2prime = c[0]*(a[1]/a[0]) - c[1]
    d2prime = d[0]*(a[1]/a[0]) - d[1]
    e2prime = e[0]*(a[1]/a[0]) - e[1]

    b3prime = b[0]*(a[2]/a[0]) - b[2]
    c3prime = c[0]*(a[2]/a[0]) - c[2]
    d3prime = d[0]*(a[2]/a[0]) - d[2]
    e3prime = e[0]*(a[2]/a[0]) - e[2]

    A = (d2prime*(b3prime/b2prime) - d3prime)/(c2prime*(b3prime/b2prime) - c3prime)
    B = (e2prime*(b3prime/b2prime) - e3prime)/(c2prime*(b3prime/b2prime) - c3prime)

    # building the 8-th degree polynomial and filtering its roots
    poly = np.poly1d([1, 0, -(C + B**2 + B*D), 0, 0, -(2*A*B + A*D), 0, 0, -(A**2)])
    roots = np.roots(poly)
    roots = [r.real for r in roots if r.real > 0 and np.isclose(r.imag, 0)]

    # multiple orbits can be produced
    orbits = []

    for r in roots:

        # computing geocentric distance and velocity 
        rho = B + A/(r**3)    
        A_prime = (d2prime - A*c2prime)/b2prime
        B_prime = (e2prime - B*c2prime)/b2prime
        rho_dot = B_prime + A_prime/(r**3)

        # computing equatorial heliocentric position and velocity
        r_ast = rho*varrho0 + r_earth
        v_ast = rho_dot*varrho0 + rho*varrho0dot_est + v_earth

        orbit = np.hstack((r_ast,v_ast))
        orbits.append(orbit)

    for orbit in orbits:
        print(orbit)


# observation dates 
obs_dates = ["2025-12-31 12:00:00 TDB", "2026-01-01 00:00:00 TDB", "2026-01-01 12:00:00 TDB"]

Laplace(obs_dates)




























