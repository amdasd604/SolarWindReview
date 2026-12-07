# Step 1: Set up and constants
# import:
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from scipy import constants as const

# constants:
# everything in SI units; converting only during plotting if  necessar (meters, kilograms, Joules, Newtons, Kelvin)
G = const.G         # Universal Constant of Gravitation - 6.6730e-11 (Newton meters squared per kilogram squared)
k_B = const.k       # Boltzman constant - 1.380649e-23 (Joules per kelvin)
m_p = const.m_p     # Mass of a proton - 1.67262192e-27 (kilograms)
M_s = 1.9885e30     # Solar Mass (kilograms)
R_s = 6.957e8       # Solar Radius (meters)

# Step 2: Definition of Physical Parameters:
# T_c = 1e6                                   # Coronal Temperature (Kelvin)
mu = 0.6                                    # Mean Molecular mass; pure ionized hydrogen = 0.5; with some helium is around 0.6 (unitless)
# c_s = np.sqrt((k_B * T_c) / (mu * m_p))     # sound speed (isothermal) (meters per second) # edit: this is commented out because different temperatures have different c_s and r_c values
# c_s_kms = c_s / 1e3                         # sound speed converted to kilometers
# r_c = (G * M_s) / (2 * (c_s ** 2))          # critical radius at which velocity equals isothermal sound speed (meters)
# r_c_sol = r_c / R_s                         # critical radius in Solar radii

# New addition step 9: Graph the family of equations resulting from the ODE (Parker's figure 1)
# it was found that from an integration of the Parker Isothermal ODE, the energy integral is found: B_c (bernoulli constant) = y^2 - 2ln(y) - 4ln(x) - 4/x
# where similar to the graphs below, we have dimensionnless radius and veloocity x and y for simplicity;
# also from understanding how when r = r_c, v = c_s, then y = 1 when x = 1; plugging (1,1) for the energy integral finds C = -3.0

print("Graphing the Family of Solutions for the Isothermal Parker ODE")
x = np.linspace(0.1, 5.0, 400) # like before, this creates an array of 400 x- values between 0.1 and 5
y = np.linspace(0.1, 3.0, 400) # same as before but values are 0.1 and 3
X, Y = np.meshgrid(x, y) # allows the pairing of the two lists x and y to make actual (x,y) coordinates

B_c = (Y**2) - (2 * (np.log(Y))) - (4 * (np.log(X))) - (4 / X) # bernoulli constant from above)

levels = [-6, -4, -3.5, -3.1, -2.9, -2.5, -0.5, 1.5] # graphing the extra contours for the other potential bernoulli values; all possible energy constants

# more matplotlib stuff to actually graph the different curves
plt.figure(figsize=(10, 6))
plt.contour(X, Y, B_c, levels = levels, colors = 'b', linestyles = 'solid') # these are the extra curves
plt.contour(X, Y, B_c, levels= [-3.0], colors = 'r', linestyles = 'solid') # this is our solar system's solution C = -3
plt.plot(1, 1, color = 'k', lw = 2)
plt.axhline(1, color = 'k', ls = '--', label = 'Critical Point')
plt.xlabel('Dimensionless Radius $(r / r_c)$', fontsize = 12)
plt.ylabel('Dimensionless Velocity $(v / c_s)$', fontsize = 12)
plt.title('Isothermal Parker Wind: Family of Solutions', fontsize = 14)
plt.xlim(0, 5)
plt.ylim(0, 3)
plt.grid(True, alpha = 0.3)
plt.legend()
plt.tight_layout()
plt.savefig('SolutionFamily.png')
plt.show()

# Step 3: Definition of the Parker Wind Isothermal Ordinary Differential Equation:
def parker_iso(x, y):
    # dimensionless where x is the ratio of radius and y is the ratio of speed:  r = x * r_c, v = y * c_s
    # replacing r and v in the differential equation we get dv/dr = (c_s / r_c) * dy/dx, where 
    
    dy_dx = (2 * y * (x - 1)) / ((x ** 2) * ((y ** 2) - 1))
    # dv_dr = (c_s / r_c) * (dy_dx)

    return dy_dx

print("Calculating the different coronal temps now")
# step 6: Compare Multiple Temperatures; I think we need a function that has both the sub and super sonic branches (pasted step 7 and 4 into here)
# c_s and r_c are also pasted as they depend on temperature 
# before, T = 1 Megakelvin; test for T = 1.5 MK and 2 MK
def isothermal_solutions(T_c):
    c_s = np.sqrt((k_B * T_c) / (mu * m_p))     # sound speed (isothermal) (meters per second)
    r_c = (G * M_s) / (2 * (c_s ** 2))          # critical radius at which velocity equals isothermal sound speed (meters)

    # Step 4: Critical Point Slope (from the work I have on my papers, I got dv/dr at r = r_c is equal to +/- c_s / r_c); dy/dx = 1
    # So we go close but not exactly 0/0 and assume y(1.001) ~ 1.001:
    x01 = 1.001
    y01 = 1.001
    x_end1 = 10 # this goes to solar radius 70, which is where real data exists (Parker's probe)
    x_eval1 = np.linspace(x01, x_end1, 500) # gives 500 evenly saced points for an actual smooth plot instead of a lined default
    rtol = 1e-6 # relative tolerance error for more accurate results
    atol = 1e-10 #absolute tolerance error; paired with rtol

    # Step 5: Integrate and Plot (using solve_ivp):
    sol_supersonic = solve_ivp(fun=parker_iso, t_span = (x01, x_end1), y0 = [y01], method='RK45', t_eval=x_eval1, dense_output=True, rtol = rtol, atol = atol)

    # Step 7: Sub sonic branch:
    x02 = 0.999 # the same reason why x01 is 1.001, we start a tiny bit away from the critical point
    y02 = 0.999 # assume y(0.999) = 0.999
    x_end2 = R_s / r_c # this will integrate inwards to the solar surface (R_s / r_c)
    x_eval2 = np.linspace(x02, x_end2, 500)

    sol_subsonic = solve_ivp(fun=parker_iso, t_span = (x02, x_end2), y0 = [y02], method='RK45', t_eval=x_eval2, dense_output=True, rtol = rtol, atol = atol)

    return {'c_s' : c_s, 'r_c' : r_c, 'xsub' : sol_subsonic.t, 'ysub' : sol_subsonic.y[0], 'xsup': sol_supersonic.t, 'ysup' : sol_supersonic.y[0]}


# now to go back to plotting all the different temperatures:
Coronal_temps = [(1.0e6, 'b'), (1.5e6, 'r'), (2.0e6, 'k')] # in Kelvin I also added colors as a tuple to each temperature (blue red and black)

sols = {} # this is a dictionary list to save solved data for the density run; k = temperature, value = solutions

plt.figure(figsize=(10, 6))

for T_c in Coronal_temps: # plots the curves for all the different temperatures; plots in solar radii and km/s 
    solution = isothermal_solutions(T_c[0]) # getting solution from function
    sols[T_c[0]] = solution # storing solution in dictionary
    # convernt x into solar radii and y into km/s; the critical radius mark also needs its own line (making values back into dimensions)
    solarRadiiSub = solution['xsub'] * (solution['r_c'] / R_s) # this is r = xr_c; if r_c is in solar radii, r is in solar radii
    velocitySub = solution['ysub'] * (solution['c_s'] / 1000) # this is v = yc_s; c_s is changed from m/s to km/s

    solarRadiiSuper = solution['xsup'] * (solution['r_c'] / R_s) # same as before but the supersonic branch
    velocitySuper = solution['ysup'] * (solution['c_s'] / 1000) # same as before but the supersonic branch

    plt.plot(solarRadiiSub, velocitySub, color = T_c[1], lw = 2, label =f'T = {T_c[0]/1e6:.1f} Megakelvin') # plots the subsonic stuff for each color
    plt.plot(solarRadiiSuper, velocitySuper, color = T_c[1], lw = 2) # same label and color

    plt.axvline((solution['r_c'] / R_s), color = T_c[1], ls = '--', alpha = 0.5, label = '$r = x * (r_c / R_s)$')
    print(f'Calculated temperature: {T_c[0]}')

# this is the rest of the plotting stuff; it ends up graphing Parker's figure 3 in Parker 1961
print("Plotting transonic solution")
plt.xlabel('Solar Radii', fontsize = 12)
plt.ylabel('Velocity (km/s)', fontsize = 12)
plt.title('Isothermal Parker Wind: Transonic Solutions for Coronal Temperatures', fontsize = 14)
plt.xlim(0, 15)
plt.ylim(0, 1000)
plt.grid(True, alpha = 0.3)
plt.legend()
plt.tight_layout()
plt.savefig('transonicIsoSol2.png')
plt.show()

# Step 8: Graph a density profile for a representative coronal temperature : 1 mega kelvin was researched to be the most accurate for the isothermal solution itself:
# the wnd speed at 1 AU is around 400-410 km/s which is around the range of observed quiet wind speeds (300-450)
# also the critical radius in most astrophysics textbooks is around 7 solar radii for the mu I chose (0.6), so 1.0 MK is more representative
# additionally, graph 1.5 MK to see a shift in coronal radius as temp increases
# the denisty profile shows that the transonic solution is physically realistic for the family of solutions provided by Parker's figure 1 (1961) as density drops to essentially 0
print("Plotting density profiles")

plt.figure(figsize = (10,8))

for T_c in Coronal_temps:
    solution = sols[T_c[0]] # bringing back stored solution
    allX = np.concatenate([solution['xsub'][::-1], solution['xsup']]) #xsub is flipped around because the x variaables goes from 0.99 down, and not from down to 0.99
    allY = np.concatenate([solution['ysub'][::-1], solution['ysup']]) # same as before

    r = allX * (solution['r_c'] / R_s) # make radius an actual dimension (change back from dimensionless X)
    rho = 1.0 / (allY * (allX**2)) # as derived, this density value is dimensionless; it is p / p_c (critical density)

    plt.semilogy(r, rho, color = T_c[1], lw = 2, label = f'T  = {T_c[0]/1e6:.1f} MK')
    plt.axvline(solution['r_c'] / R_s, color = T_c[1], ls = '--', alpha = 0.5)

#last bit of plotting stuff
plt.xlabel('Solar Radii', fontsize = 12)
plt.ylabel('$\\rho / \\rho_c$', fontsize = 12)
plt.title('Isothermal Parker Wind: Density Profiles for Coronal Temperatures', fontsize = 14)
plt.xlim(0, 20)
plt.ylim(0.01, 100)
plt.grid(True, alpha = 0.3, which='both')
plt.legend()
plt.tight_layout()
plt.savefig('density_profiles.png')
plt.show()