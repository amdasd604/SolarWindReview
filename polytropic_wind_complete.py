# Note that this is all the code from the isothermal version, without the comments, and then the polytropic with its comments for the changes/additions

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider # new import for the ability to slide between gamma values
from scipy import constants as const

G = const.G
k_B = const.k
m_p = const.m_p
M_s = 1.9885e30
R_s = 6.957e8
mu = 0.6
T_escape = (mu * m_p * G * M_s) / (k_B * R_s)
T = 1.5e6 # this is the temperature needed to graph the dimensioned family of solutions

# New Change! Options for the graphs you want: (adds the polytropic option)
print("Graph Isothermal or Polytropic Wind?")
windType = input("Type 0 for Iso, 1 for Poly: ")

# Module 1 StufF: Module 2 editted the old family of solutions into 3D graphs that made it dimensionless and dimensioned
# based on the differences between dimensioned graphs and nondimensioned, the extra code will be remobed
if int(windType) == 0:
    print("Options: 0: Family of Solutions, 1: Isothermal Solutions and Density Profile")
    iOp = input("Type the number: ")            # ask the user what graph they want

    if int(iOp) == 0: #if the input is this do this
        

        print("Graphing the Family of Solutions for the Isothermal Parker ODE")
        x = np.linspace(0.1, 5.0, 100)      # these values of 5 and 2.28 were determined by the old v(r) plots
        y = np.linspace(0.001, 2.28, 100)   
        X, Y = np.meshgrid(x, y) # combine the grids of x and y 
        dimension = input("Enter 0 for 3D Dimensions, 1 for 2D Dimensionless: ")
        # both versions calculate 3D graphs instead of the initial 2D graph. This time there are two versions; 1 with dimensions (plots Energy), other with a dimensionless constant

        if int(dimension) == 0:
            p_0 = 5e-13 # both the temperature and initial density are measured variables required to graph this dimensionally
            c_s = np.sqrt((k_B * T) / (mu * m_p)) 
            r_c = (G * M_s) / (2 * (c_s ** 2)) # these are for convertions later on

            ln_p_c = np.log(p_0) - (2 * (r_c / R_s)) + 1.5 # this formula is found derived on page 19
            p_c = np.exp(ln_p_c)

            velocity = Y * c_s # dimensionalize the Y and X
            radius = X * r_c
            density = p_c / (Y * (X ** 2))

            print('Temperature as 1.5 MK and initial density of 0.50 pico kg per meters cubed')
            # so we know that E = 1/2  * v **2 - GM/r + c_s** 2 * ln(p); p can be gathered from the density profile: p = p_0 * ((r_c / r ) ** 2) * (c_s / v)
            E = ((velocity ** 2) / 2) - ((G * M_s) / radius) + ((c_s ** 2) * np.log(density))
            
            # Now everything is in actual units, but for easier reading, make radius in terms of Solar Radii and velocity in terms of km/s
            radius_converted = radius / R_s
            velocity_converted = velocity / 1000

            fig = plt.figure(figsize=(10,7)) # this is a change from before; this I beleive is more efficient
            ax = fig.add_subplot(111, projection = '3d')

            surface = ax.plot_surface(radius_converted, velocity_converted, E, cmap ='plasma', edgecolor='k')

            ax.set_xlabel('Solar Radii', fontsize = 12)
            ax.set_ylabel('Velocity (km / s)', fontsize = 12)
            ax.set_zlabel('Energy (J / kg)', fontsize = 12)
            ax.set_title('Isothermal Parker Wind: Family of Solutions', fontsize =14)
            
            plt.tight_layout()
            plt.savefig('IsothermalSolFamily3D-D.png')
            plt.show()

        elif int(dimension) == 1:
            print("Graphing the Family of Solutions for the Isothermal Parker ODE")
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
            plt.ylim(0, 2.28)
            plt.grid(True, alpha = 0.3)
            plt.legend()
            plt.tight_layout()
            plt.show()
        
        else:
            print("Invalid Entry. Please Try Again")

    elif int(iOp) == 1: # no changes here other than removing all comments and removing a print statement
        def parker_iso(x, y):
            dy_dx = (2 * y * (x - 1)) / ((x ** 2) * ((y ** 2) - 1))
            return dy_dx

        print("Calculating the different coronal temps now")
        def isothermal_solutions(T_c):
            c_s = np.sqrt((k_B * T_c) / (mu * m_p))
            r_c = (G * M_s) / (2 * (c_s ** 2))

            x01 = 1.001
            y01 = 1.001
            x_end1 = 10
            x_eval1 = np.linspace(x01, x_end1, 100)
            rtol = 1e-6
            atol = 1e-10 

            sol_supersonic = solve_ivp(fun=parker_iso, t_span = (x01, x_end1), y0 = [y01], method='RK45', t_eval=x_eval1, dense_output=True, rtol = rtol, atol = atol)

            x02 = 0.999
            y02 = 0.999
            x_end2 = R_s / r_c
            x_eval2 = np.linspace(x02, x_end2, 100)

            sol_subsonic = solve_ivp(fun=parker_iso, t_span = (x02, x_end2), y0 = [y02], method='RK45', t_eval=x_eval2, dense_output=True, rtol = rtol, atol = atol)

            return {'c_s' : c_s, 'r_c' : r_c, 'xsub' : sol_subsonic.t, 'ysub' : sol_subsonic.y[0], 'xsup': sol_supersonic.t, 'ysup' : sol_supersonic.y[0]}

        Coronal_temps = [(1.0e6, 'b'), (1.5e6, 'r'), (2.0e6, 'k')]

        sols = {}

        plt.figure(figsize=(10, 6))

        for T_c in Coronal_temps:
            solution = isothermal_solutions(T_c[0])
            sols[T_c[0]] = solution

            solarRadiiSub = solution['xsub'] * (solution['r_c'] / R_s)
            velocitySub = solution['ysub'] * (solution['c_s'] / 1000)

            solarRadiiSuper = solution['xsup'] * (solution['r_c'] / R_s)
            velocitySuper = solution['ysup'] * (solution['c_s'] / 1000)

            plt.plot(solarRadiiSub, velocitySub, color = T_c[1], lw = 2, label =f'T = {T_c[0]/1e6:.1f} Megakelvin')
            plt.plot(solarRadiiSuper, velocitySuper, color = T_c[1], lw = 2)

            plt.axvline((solution['r_c'] / R_s), color = T_c[1], ls = '--', alpha = 0.5, label = '$r = x * (r_c / R_s)$')

        print("Plotting transonic solution")
        plt.xlabel('Solar Radii', fontsize = 12)
        plt.ylabel('Velocity (km/s)', fontsize = 12)
        plt.title('Isothermal Parker Wind: Transonic Solutions for Coronal Temperatures', fontsize = 14)
        plt.xlim(0, 15)
        plt.ylim(0, 500)
        plt.grid(True, alpha = 0.3)
        plt.legend()
        plt.tight_layout()
        plt.savefig('transonicIsoSol2.png')
        plt.show()

        print("Plotting density profiles")

        plt.figure(figsize = (10,8))

        for T_c in Coronal_temps:
            solution = sols[T_c[0]]
            allX = np.concatenate([solution['xsub'][::-1], solution['xsup']])
            allY = np.concatenate([solution['ysub'][::-1], solution['ysup']])

            r = allX * (solution['r_c'] / R_s)
            rho = 1.0 / (allY * (allX**2))

            plt.semilogy(r, rho, color = T_c[1], lw = 2, label = f'T  = {T_c[0]/1e6:.1f} MK')
            plt.axvline(solution['r_c'] / R_s, color = T_c[1], ls = '--', alpha = 0.5)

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
    
    else:
        print("Invalid Entry. Please Try Again")

#Module 2 stuff: adding a polytropic option, having a 3D family of solutions with dimensions and without dimensions; 
# based on the differences between dimensioned graphs and nondimensioned, the extra code will be remobed; it was found that the dimensioned vs dimensioneless is useless; instead I'll change one to a 2D interactable contour plot.
elif int(windType) == 1:
    # The Family of Solutions (plotting the 3D graph); Similar to the Iso 3D, I want to make this into a 3D, with changable gamma values:
    print("Graphing the Family of Solutions for the Polytropic Parker ODE")

    # B_c = (Y**2) - (2 * (np.log(Y))) - (4 * (np.log(X))) - (4 / X) # old energy dimensionless integral
    print("Options: 0: Family of Solutions, 1: Polytropic Solutions and Temperature Profile")
    iOp = input("Type the number: ")

    x = np.linspace(0.1, 5.0, 100)
    y = np.linspace(0.001, 2.28, 100)
    X, Y = np.meshgrid(x, y)

    if int(iOp) == 0:
        print("Graphing the Family of Solutions for the Polytropic Parker ODE")
        dimension = input("Enter 0 for 3D, 1 for 2D: ")
        # both versions calculate 3D graphs instead of the initial 2D graph. This time there are two versions; 1 with dimensions (plots Energy), other with a dimensionless constant
        # update; one version creates an interactable 3D, the other makes an interactable contoured 2D
        print('Temperature is at 1.5 Mega Kelvin')

        if int(dimension) == 0: # this is just the 3D stuff
            def polytropic_surface_D(gamma): # Unfortunetly, the energy surface actually depends on 3 variables (radius, velcoty, and gamma)
                # however, 4D graphs are essentially impossible to visualize, but because 1 <= gamma < 5/3, we can have gamma be a widget slider from matplotlib
                # but because the widget updates the gamma value, it requires a function to reset the r, v, and E values. So this is the function for that
                c_s_0_sq = (gamma * k_B * T) / (mu * m_p) # formula on page 18
                E_0 = ((c_s_0_sq) / (gamma - 1)) - ((G * M_s) / R_s) # this is the energy at the base of the sun; it should be constant throughout
                c_sc_2 = E_0 * ((2 * (gamma - 1)) / (5 - (3 * gamma))) # calculating for c_sc given the E = E calc on page 20 
                c_sc = np.sqrt(c_sc_2)

                r_c = (G * M_s) / (2 * c_sc_2)

                # so we know that E = 1/2  * v **2 - GM/r + c_s** 2 * ln(p); p can be gathered from the density profile: p = p_0 * ((r_c / r ) ** 2) * (c_s / v)
                # E = ((velocity ** 2) / 2) - ((G * M_s) / radius) + ((c_s ** 2) * np.log(density)) # this is the isothermal energy equation with dimensions
                # without dimensions and with gamma it is the following, where g = gamma:
                B_c = ((Y ** 2) / 2) + ((1 / (gamma -1)) * (((X ** 2) * Y) ** (1- gamma))) - (2 / X) # this is all calculated on page 16
                E = B_c * (c_sc ** 2) # making it have dimensions again

                radius = (X * r_c) / R_s
                velocity = (Y * c_sc) / 1000 #dimension units for plotting
                return radius, velocity, E

            gamma_0 = 1.1
            R, V, E = polytropic_surface_D(gamma_0)

            fig = plt.figure(figsize=(10,7))
            fig.subplots_adjust(bottom = 0.2) # adds space for a slider at the bottom
            axi = fig.add_subplot(111, projection = '3d')

            surface = axi.plot_surface(R, V, E, cmap='plasma', edgecolor='k', alpha = 0.9)

            def add_labels(axi): # this will be another function to help reset axes because axes also reset
                axi.set_xlabel('Solar Radii', fontsize = 12)
                axi.set_ylabel('Velocity (km / s)', fontsize = 12)
                axi.set_zlabel('Energy (J / kg)', fontsize = 12)
                axi.set_title('Polytropic Parker Wind: Family of Solutions', fontsize =14)
                
            add_labels(axi)

            # This is the really new stuff: Figuring out how to add the slider widget:
            gamma_slider = Slider(ax= plt.axes([0.2, 0.05, 0.6, 0.1]), label= r'$\gamma$', valmin = 1.01, valmax= 1.12, valinit= gamma_0, valstep= 0.01)
            # the upper limit for a transonic wind to exist given our temperature of 1.5 MK is actually only 1.12. Our solar system edges the limit with its gamma value at around 1.1
            # whats also interesting is that the sun's surface is only ~5800 K. That means something heats up the corona to ~1.5 MK, which is just enough to create transonic wind

            #then I need a final function for interactivity that updates everying; the previous two functions help update only axes and recalculate values
            def update(val):
                current_gam = gamma_slider.val
                R_new, V_new, E_new = polytropic_surface_D(current_gam)
                axi.clear()
                axi.plot_surface(R_new, V_new, E_new, cmap='plasma', edgecolor='k', alpha = 0.9)
                add_labels(axi)
                
            # finally call the function to update everytime the slider is changed and show:
            gamma_slider.on_changed(update)
            plt.show()

        elif int(dimension) == 1: # this is 2D stuff
            print("Graphing the 2D Contoured Family of Solutions for the Isothermal Parker ODE")
            def polytropic_surface_2D(gamma):
                B_c = ((Y ** 2) / 2) + ((1 / (gamma -1)) * (((X ** 2) * Y) ** (1- gamma))) - (2 / X) # the energy integral
                E_c = (5 - (3 * gamma)) / (2 * (gamma -1)) # the different levels for the critical energy
                return B_c, E_c

            def levels(E_c): # function to help make the levels 
                u = np.array([-3, -2, -1, 1, 2, 3]) # kinda like the old "levels list", but this time its un-edited and its a np array
                offsets = (u ** 3) / 10 # should create [-27, -8, -1, 1, 8, 27]
                return E_c + offsets # if E_c was -3, then this should return [-5.7, -3.8, -3.1, -3.0, -2.9, -2.2, -0.3] as a numpy array

            gamma_0 = 1.1 # initial gamma value; more accurately observed
            B_c, E_c = polytropic_surface_2D(gamma_0) # initial dimensionless constant and energy level for the initial gamma

            fig, ax = plt.subplots(figsize=(10, 7)) # I havent used this before but what this does is it makes a parent fig and child ax
            # the fig becomes the entire thing: the ax child and the slider and stuff (because its created first)
            # the ax becomes the child of fig, and it becomes the plot: axes, title, labels, contours, and lines
            # this allows me to do the commmand ax.clear() without clearing the slider, which is another child of parent fig
            fig.subplots_adjust(bottom= 0.2)

            def draw(B, E): # this manipulates the child ax so that the entire plot resets and adapts depending on the slider
                ax.clear()

                # the graphing of all the curves; 
                ax.contour(X, Y, B, levels = levels(E), colors = 'k', linestyles = 'solid')
                ax.contour(X, Y, B, levels = [E], colors = 'r')
                # the first line takes the levels function we made and makes different energy values for the "non solution" curves 
                # (like we did with levels in old code); then in the next line, levels is just called as the correct energy level, so its like calling E = -3 in the isothermal code

                #Extra lines to point out the critical point and its reference lines
                ax.plot(1, 1, marker = 'o', color = 'r', label = rf'Critical Point ($\tilde{{E}}_{{critical}} = {E}$)')
                
                ax.set_xlabel('Dimensionless Radius $(r / r_c)$', fontsize = 12)
                ax.set_ylabel('Dimensionless Velocity $(v / c_{sc})$', fontsize = 12)
                ax.set_title('Polytropic Parker Wind: Family of Solutions', fontsize = 14)
                ax.grid(True, alpha = 0.3)
                ax.legend()

            draw(B_c, E_c)

            slider = plt.axes([0.2, 0.05, 0.6, 0.1]) # this creates that second child in fig that is the slider
            gamma_slider = Slider(ax= slider, label= r'$\gamma$', valmin = 1.01, valmax= 1.6, valinit= gamma_0, valstep= 0.01)
            # so the true physical limit to gamma is 1.5 due to gravity. Past gamma 1.5 it is impossible for there to exist a steady transonic wind; an extra 0.1 is to show what happens past 1.5 (the gravitational limit)
            def update(val):
                current_gam = gamma_slider.val
                B_new, E_new = polytropic_surface_2D(current_gam) # just like the last function update in dimension == 0, this does the same
                draw(B_new, E_new)
                fig.canvas.draw_idle()

            gamma_slider.on_changed(update)
            plt.show()

        else:
            print("Invalid Entry. Please Try Again")

    elif int(iOp) == 1:
        print("Graphing the Polytropic Solutions and Temperature Profile, in addition to the Mass Loss Rate")
        # the purpose of this is to copy exactly the same thing we did with the isothermal stuff, but adapt it to the math of the gamma variable, and also add a temperature slider

        # like before, make a function that solves the ODE
        def polytropic_ode(x, y, gamma):
            # to write the ODE easier, I will seperate the numerator and denominator like I did to derive the L'hopital equation for slope:
            # numerator = 2 * (x ** (3 - (2 * gamma))) * (y ** (2 - gamma)) - (2 * gamma)
            numerator = 2 * y * ((x * (((x ** 2) * y) ** (1 - gamma))) -1) # this is the unsimplifed version test
            denominator = ((x ** 2) * (y ** 2)) - ((x ** (4 - (2 * gamma))) * (y ** (1 - gamma)))
            return numerator / denominator

        # then a helper function for the L'hopital formula for dy/dx at the critical point; this is derived on pg 22 because gamma changes the slope at the critical point
        def slope_at_crit(gamma):
            dy_dx = (((2 * (1 - gamma)) + np.sqrt(10 - (6 * gamma))) / (1 + gamma))
            return dy_dx
            
        saved_data = {}

        def dimensionless_polytropic_solutions(gamma): # this is literally a copy of the old function polytropic_solutions, but its purely dimensionless;
            S = slope_at_crit(gamma)
            if S <= 0 or np.isnan(S): # shield if an invalid gamma enters
                saved_data[gamma] = (None, None)
                return
            
            # Subosnic stuff:
            x_start_sub = 0.99
            x_end_sub = 0.03
            y_sub_start = 1 - (0.01 * S)
            x_span_sub = np.linspace(x_start_sub, x_end_sub, 200)

            #tolerances
            atol = 1e-8
            rtol = 1e-7

            # supersonic stuff:
            x_start_super = 1.01
            x_end_super = 400
            y_super_start = 1+ (0.01 * S)
            x_span_super = np.linspace(x_start_super, x_end_super, 200)

            # actual calculations:
            sol_subsonic = solve_ivp(fun = polytropic_ode, t_span= (x_start_sub, x_end_sub), y0= [y_sub_start], args= (gamma,), method='LSODA', t_eval= x_span_sub, dense_output=True, rtol = rtol, atol = atol)
            sol_supersonic = solve_ivp(fun = polytropic_ode, t_span= (x_start_super, x_end_super), y0= [y_super_start], args= (gamma,), method='LSODA', t_eval= x_span_super, dense_output=True, rtol = rtol, atol = atol)

            X = np.concatenate((sol_subsonic.t[::-1], sol_supersonic.t))
            Y = np.concatenate((sol_subsonic.y[0][::-1], sol_supersonic.y[0]))

            saved_data[gamma] = (X, Y)

        # now we make a function that takes the dimensionless formula from before and produces r_c and c_sc via temperature:
        # recall that becuase of the reality of our solar system, 1.12 is the max gamma value that is realistically possible; 1.5 gamma is the gravitational limit imposed upon any sun; 1.667 is the mathematical limit
        # it is necessary to have a shield where if gamma is too high for the temperature, then that curve is not graphed. This makes it possible that if we have a high temp on the slider, this new possible gamma value appears
        
        def dimensionalize(gamma, T): # shields are here
            T_min = T_escape * ((gamma - 1) / gamma)
            T_max = T_escape * ((gamma + 1) / (4 * gamma))

            if gamma == 1:
                c_sc = np.sqrt((k_B * T) / (mu * m_p))
                r_c = ((G * M_s) / (2 * (c_sc**2)))

            elif T > T_max or T < T_min:
                return None, None

            else:
                c_s_0_sq = (gamma * k_B * T) / (mu * m_p)
                E_0 = ((c_s_0_sq) / (gamma - 1)) - ((G * M_s) / R_s)
                c_sc_2 = E_0 * ((2 * (gamma - 1)) / (5 - (3 * gamma))) # these three formulas are from function polytropic_surface_D
                c_sc = np.sqrt(c_sc_2)
                r_c = (G * M_s) / (2 * c_sc_2)

            return r_c, c_sc

        fig, ax = plt.subplots(figsize=(10, 7))
        fig.subplots_adjust(bottom= 0.2)

        def gamma_loopToPlot(gammas, T): # so what this function does is it has the code do the graphing  to plot every time the slider changes; its essentially a copy of the function draw()
            ax.clear() #clears the graph before plotting

            for gamma in gammas: #loops for all gamma curves
                X, Y = saved_data[gamma[0]]
                if X is None or Y is None:
                    continue
                r_c, c_sc = dimensionalize(gamma[0], T)
                if r_c is None or c_sc is None:
                    continue # this should allow the loop to skip to a next gamma value if hte gamma and temperature values wont work for the given temp

                X_dimensionalized = X * (r_c / R_s) # solar radii
                Y_dimensionalized = Y * (c_sc / 1000) #km/s

                ax.plot(X_dimensionalized, Y_dimensionalized, color = gamma[1], lw = 2, label = rf'$\gamma$= {gamma[0]}')
                ax.axvline((r_c / R_s), color = gamma[1], ls = '--', alpha = 0.5, label = '$r = x * (r_c / R_s)$')

                ax.set_title('Polytropic Solutions: v(r) plots')
                ax.set_xlabel('Solar Radii', fontsize = 12)
                ax.set_ylabel('Wind Velocity (km/s)', fontsize = 12)

                ax.set_xlim(0, 25)
                ax.grid(True, alpha = 0.3)
                ax.legend()
            
        gammas = [(1.0, 'y'), (1.05, 'k'), (1.1, 'b'), (1.15, 'g'), (1.20, 'r'), (1.25, 'c'), (1.3, 'm'), (1.35, 'y'), (1.40, 'k'), (1.45, 'b')]
        # gamma = 5/3 is the edge of gamma's bounds: 1 < gamma < 5/3. On page 14, this upper bound is derived. At such high gamma, temperature cools too fast to have enough energy for transonic flow

        for gamma in gammas: # this creates saved_data that gamma_loopToPlot can refer to without having to run solve_ivp a bunch of times
            dimensionless_polytropic_solutions(gamma[0])

        gamma_loopToPlot(gammas, T) # rememember the initial T is equal to 1.5e6 (so this plots the default curves)

        slider = plt.axes([0.2, 0.05, 0.6, 0.1])
        temp_slider = Slider(ax= slider, label= 'Temperature:', valmin = 0.8, valmax= 8, valinit= T, valstep= 0.1) # increase valmax to like something that can handle 1.5 = gamma

        def update(val): #updates the graph
            current_temp = temp_slider.val * 1e6 # this takes the temperature value from the slider
            gamma_loopToPlot(gammas, current_temp) # we already have gammas defined; it doesn't need to be redefined, so we re do the function with a new temperature
            fig.canvas.draw_idle()

        temp_slider.on_changed(update)
        plt.show()
 
        print("Plotting Temperature profiles")
        # recall that the formula for the temperature profile is T(r) = (((solution['xsub'] ** 2) * solution['ysub'] ) ** (1 - gamma)) * T
        #all this code is essentially the same as the density plots except for the fact that we have to adjust for the new functions

        plt.figure(figsize = (10,8))

        for gamma in gammas:
            X, Y = saved_data[gamma[0]]
            if X is None or Y is None:
                continue
            temp_curve = (((X ** 2) * Y ) ** (1 - gamma[0])) 

            plt.loglog(X, temp_curve, color = gamma[1], lw = 2, label = rf'$\gamma$= {gamma[0]}')
            plt.axvline(1, color = gamma[1], ls = '--', alpha = 0.5)

        plt.xlabel('Dimensionless Radius $(r/r_c)$', fontsize = 12)
        plt.ylabel('Dimensionless Temperature $(T / T_0)$', fontsize = 12)
        plt.title('Polytropic Parker Wind: Temperature Profiles for Gamma Values', fontsize = 14)
        plt.grid(True, alpha = 0.3, which='both')
        plt.legend()
        plt.tight_layout()
        plt.savefig('Temp_profiles.png')
        plt.show()

        print("Solving the Mass Loss Rate Constant")
        
        ###
        # You compute ρ ∝ 1/(yx²) implicitly but never evaluate Ṁ numerically or check it's constant along the solution. 
        # This is 10 lines: for each γ, take your saved (X, Y), compute Ṁ(x) = 4π x² Y (in units of ρ_c c_sc r_c²), 
        # plot vs. radius to verify constancy, then dimensionalize with a chosen ρ_c to get kg/s
        #  and compare to the solar value (~2×10⁻¹⁴ M_☉/yr ≈ 1.3×10⁹ kg/s).
        # The comparison to the real Sun is the point — 
        # it will come out orders of magnitude off, which is itself a great result for your "what γ
        # means" note, because isothermal/polytropic models over-predict coronal densities.
        ###
    else:
        print("Either you would like to see how gamma and temperature change critical radius (for all stars)")
        print(" Or you entered an Invalid Input. If Invalid Input: Please Try Again, if not, type below")
        want = input("Type 1 for critical radius relationship graph for our solarsystem or 0 for the relationship for all stars: ")

        if int(want) == 1:
            print("This relationship is heavily used in the calculations of the dimenionalized 3D and 2D plots")

            g_vals = np.linspace(1.0, 1.5, 100)
            T_vals = np.linspace(0.8e6, 8e6, 100)
            g, T_0 = np.meshgrid(g_vals, T_vals)

            r_c = (G * M_s * mu * m_p * R_s * (5 - (3 * g))) / ((4 * g * k_B * T_0 * R_s) - (4 * mu * m_p * G * M_s * (g - 1)))
            # where radius and mass are a star's mass & radius, and the mmw is the mean molecular weight

            # the max r_c is when gamma is 
 
            r_c_clipped = np.ma.masked_where((r_c < R_s) | (r_c > 6e9), r_c) # this will have it so that all non-transonic winds are not graphed (the r_c must be above R_s) and r
            
            fig = plt.figure(figsize=(10,7))
            ax = fig.add_subplot(111, projection = '3d')

            surface = ax.plot_surface(g, T_0, r_c_clipped, cmap ='plasma', edgecolor='k')

            ax.set_zlim(R_s, 6e9)
            ax.set_xlabel('Gamma', fontsize = 12)
            ax.set_ylabel('Temperature', fontsize = 12)
            ax.set_zlabel('Critical Radius', fontsize = 12)
            ax.set_title('How Critical Radius Changes Based on Gamma and Temperature for our Solar System', fontsize =14)

            plt.tight_layout()
            plt.show()

        if int(want) == 0:
            print("Printing the relationship between gamma and temperature for all stars")


        
# back up else statement to not cause errors:
else:
    print("Invalid input. Please Try Again")
