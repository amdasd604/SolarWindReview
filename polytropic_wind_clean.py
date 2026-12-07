# Parker solar wind models, isothermal and polytropic. Rationale: README.md
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
from scipy import constants as const

G = const.G
k_B = const.k
m_p = const.m_p
M_s = 1.9885e30
R_s = 6.957e8
mu = 0.6
# scale temperature where k*T/(mu*m_p) = G*M/R_s
T_escape = (mu * m_p * G * M_s) / (k_B * R_s)
# default coronal temperature (K)
T = 1.5e6

print("Graph Isothermal or Polytropic Wind?")
windType = input("Type 0 for Iso, 1 for Poly: ")

if int(windType) == 0:
    print("Options: 0: Family of Solutions, 1: Isothermal Solutions and Density Profile")
    iOp = input("Type the number: ")

    if int(iOp) == 0:
        print("Graphing the Family of Solutions for the Isothermal Parker ODE")
        x = np.linspace(0.1, 5.0, 100)
        y = np.linspace(0.001, 2.28, 100)
        X, Y = np.meshgrid(x, y)
        dimension = input("Enter 0 for 3D Dimensions, 1 for 2D Dimensionless: ")

        if int(dimension) == 0:
            # base density (kg/m^3)
            p_0 = 5e-13
            c_s = np.sqrt((k_B * T) / (mu * m_p))
            r_c = (G * M_s) / (2 * (c_s ** 2))

            # critical density from base density (derivation in README)
            ln_p_c = np.log(p_0) - (2 * (r_c / R_s)) + 1.5
            p_c = np.exp(ln_p_c)

            velocity = Y * c_s
            radius = X * r_c
            density = p_c / (Y * (X ** 2))

            print('Temperature as 1.5 MK and initial density of 0.50 pico kg per meters cubed')

            # energy per unit mass: v^2/2 - GM/r + c_s^2 ln(rho)
            E = ((velocity ** 2) / 2) - ((G * M_s) / radius) + ((c_s ** 2) * np.log(density))

            radius_converted = radius / R_s
            velocity_converted = velocity / 1000

            fig = plt.figure(figsize=(10,7))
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
            B_c = (Y**2) - (2 * (np.log(Y))) - (4 * (np.log(X))) - (4 / X)

            levels = [-6, -4, -3.5, -3.1, -2.9, -2.5, -0.5, 1.5]

            plt.figure(figsize=(10, 6))
            plt.contour(X, Y, B_c, levels = levels, colors = 'b', linestyles = 'solid')
            plt.contour(X, Y, B_c, levels= [-3.0], colors = 'r', linestyles = 'solid')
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

    elif int(iOp) == 1:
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

elif int(windType) == 1:
    print("Graphing the Family of Solutions for the Polytropic Parker ODE")

    print("Options: 0: Family of Solutions, 1: Polytropic Solutions and Temperature Profile")
    iOp = input("Type the number: ")

    x = np.linspace(0.1, 5.0, 100)
    y = np.linspace(0.001, 2.28, 100)
    X, Y = np.meshgrid(x, y)

    if int(iOp) == 0:
        print("Graphing the Family of Solutions for the Polytropic Parker ODE")
        dimension = input("Enter 0 for 3D, 1 for 2D: ")

        print('Temperature is at 1.5 Mega Kelvin')

        if int(dimension) == 0:
            def polytropic_surface_D(gamma):
                # base sound speed^2, base energy, critical sound speed^2 (derivation in README)
                c_s_0_sq = (gamma * k_B * T) / (mu * m_p)
                E_0 = ((c_s_0_sq) / (gamma - 1)) - ((G * M_s) / R_s)
                c_sc_2 = E_0 * ((2 * (gamma - 1)) / (5 - (3 * gamma)))
                c_sc = np.sqrt(c_sc_2)

                r_c = (G * M_s) / (2 * c_sc_2)

                # dimensionless polytropic energy integral
                B_c = ((Y ** 2) / 2) + ((1 / (gamma -1)) * (((X ** 2) * Y) ** (1- gamma))) - (2 / X)
                E = B_c * (c_sc ** 2)

                radius = (X * r_c) / R_s
                velocity = (Y * c_sc) / 1000
                return radius, velocity, E

            gamma_0 = 1.1
            R, V, E = polytropic_surface_D(gamma_0)

            fig = plt.figure(figsize=(10,7))
            fig.subplots_adjust(bottom = 0.2)
            axi = fig.add_subplot(111, projection = '3d')

            surface = axi.plot_surface(R, V, E, cmap='plasma', edgecolor='k', alpha = 0.9)

            def add_labels(axi):
                axi.set_xlabel('Solar Radii', fontsize = 12)
                axi.set_ylabel('Velocity (km / s)', fontsize = 12)
                axi.set_zlabel('Energy (J / kg)', fontsize = 12)
                axi.set_title('Polytropic Parker Wind: Family of Solutions', fontsize =14)

            add_labels(axi)

            gamma_slider = Slider(ax= plt.axes([0.2, 0.05, 0.6, 0.1]), label= r'$\gamma$', valmin = 1.01, valmax= 1.12, valinit= gamma_0, valstep= 0.01)

            def update(val):
                current_gam = gamma_slider.val
                R_new, V_new, E_new = polytropic_surface_D(current_gam)
                axi.clear()
                axi.plot_surface(R_new, V_new, E_new, cmap='plasma', edgecolor='k', alpha = 0.9)
                add_labels(axi)

            gamma_slider.on_changed(update)
            plt.show()

        elif int(dimension) == 1:
            print("Graphing the 2D Contoured Family of Solutions for the Isothermal Parker ODE")
            def polytropic_surface_2D(gamma):
                B_c = ((Y ** 2) / 2) + ((1 / (gamma -1)) * (((X ** 2) * Y) ** (1- gamma))) - (2 / X)
                # critical-point energy level
                E_c = (5 - (3 * gamma)) / (2 * (gamma -1))
                return B_c, E_c

            def levels(E_c):
                u = np.array([-3, -2, -1, 1, 2, 3])
                offsets = (u ** 3) / 10
                return E_c + offsets

            gamma_0 = 1.1
            B_c, E_c = polytropic_surface_2D(gamma_0)

            fig, ax = plt.subplots(figsize=(10, 7))

            fig.subplots_adjust(bottom= 0.2)

            def draw(B, E):
                ax.clear()

                ax.contour(X, Y, B, levels = levels(E), colors = 'k', linestyles = 'solid')
                ax.contour(X, Y, B, levels = [E], colors = 'r')

                ax.plot(1, 1, marker = 'o', color = 'r', label = rf'Critical Point ($\tilde{{E}}_{{critical}} = {E}$')

                ax.set_xlabel('Dimensionless Radius $(r / r_c)$', fontsize = 12)
                ax.set_ylabel('Dimensionless Velocity $(v / c_{sc})$', fontsize = 12)
                ax.set_title('Polytropic Parker Wind: Family of Solutions', fontsize = 14)
                ax.grid(True, alpha = 0.3)
                ax.legend()

            draw(B_c, E_c)

            slider = plt.axes([0.2, 0.05, 0.6, 0.1])
            gamma_slider = Slider(ax= slider, label= r'$\gamma$', valmin = 1.01, valmax= 1.6, valinit= gamma_0, valstep= 0.01)

            def update(val):
                current_gam = gamma_slider.val
                B_new, E_new = polytropic_surface_2D(current_gam)
                draw(B_new, E_new)
                fig.canvas.draw_idle()

            gamma_slider.on_changed(update)
            plt.show()

        else:
            print("Invalid Entry. Please Try Again")

    elif int(iOp) == 1:
        print("Graphing the Polytropic Solutions and Temperature Profile")

        def polytropic_ode(x, y, gamma):
            # x = r/r_c, y = v/c_sc
            numerator = 2 * y * ((x * (((x ** 2) * y) ** (1 - gamma))) -1)
            denominator = ((x ** 2) * (y ** 2)) - ((x ** (4 - (2 * gamma))) * (y ** (1 - gamma)))
            return numerator / denominator

        def slope_at_crit(gamma):
            # L'Hopital slope of the transonic solution at (1, 1)
            dy_dx = (((2 * (1 - gamma)) + np.sqrt(10 - (6 * gamma))) / (1 + gamma))
            return dy_dx

        saved_data = {}

        def dimensionless_polytropic_solutions(gamma):
            S = slope_at_crit(gamma)
            # S <= 0 means no transonic solution (gamma >= 3/2)
            if S <= 0 or np.isnan(S):
                saved_data[gamma] = (None, None)
                return

            # start 0.01 from the critical point along slope S
            x_start_sub = 0.99
            x_end_sub = 0.03
            y_sub_start = 1 - (0.01 * S)
            x_span_sub = np.linspace(x_start_sub, x_end_sub, 200)

            atol = 1e-8
            rtol = 1e-7

            x_start_super = 1.01
            x_end_super = 400
            y_super_start = 1+ (0.01 * S)
            x_span_super = np.linspace(x_start_super, x_end_super, 200)

            sol_subsonic = solve_ivp(fun = polytropic_ode, t_span= (x_start_sub, x_end_sub), y0= [y_sub_start], args= (gamma,), method='LSODA', t_eval= x_span_sub, dense_output=True, rtol = rtol, atol = atol)
            sol_supersonic = solve_ivp(fun = polytropic_ode, t_span= (x_start_super, x_end_super), y0= [y_super_start], args= (gamma,), method='LSODA', t_eval= x_span_super, dense_output=True, rtol = rtol, atol = atol)

            X = np.concatenate((sol_subsonic.t[::-1], sol_supersonic.t))
            Y = np.concatenate((sol_subsonic.y[0][::-1], sol_supersonic.y[0]))

            saved_data[gamma] = (X, Y)

        def dimensionalize(gamma, T):
            # temperature window for a transonic wind (derivation in README)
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
                c_sc_2 = E_0 * ((2 * (gamma - 1)) / (5 - (3 * gamma)))
                c_sc = np.sqrt(c_sc_2)
                r_c = (G * M_s) / (2 * c_sc_2)

            return r_c, c_sc

        fig, ax = plt.subplots(figsize=(10, 7))
        fig.subplots_adjust(bottom= 0.2)

        def gamma_loopToPlot(gammas, T):
            ax.clear()

            for gamma in gammas:
                X, Y = saved_data[gamma[0]]
                if X is None or Y is None:
                    continue
                r_c, c_sc = dimensionalize(gamma[0], T)
                if r_c is None or c_sc is None:
                    continue

                X_dimensionalized = X * (r_c / R_s)
                Y_dimensionalized = Y * (c_sc / 1000)

                ax.plot(X_dimensionalized, Y_dimensionalized, color = gamma[1], lw = 2, label = rf'$\gamma$= {gamma[0]}')
                ax.axvline((r_c / R_s), color = gamma[1], ls = '--', alpha = 0.5, label = '$r = x * (r_c / R_s)$')

                ax.set_title('Polytropic Solutions: v(r) plots')
                ax.set_xlabel('Solar Radii', fontsize = 12)
                ax.set_ylabel('Wind Velocity (km/s)', fontsize = 12)

                ax.set_xlim(0, 25)
                ax.grid(True, alpha = 0.3)
                ax.legend()

        gammas = [(1.0, 'y'), (1.05, 'k'), (1.1, 'b'), (1.15, 'g'), (1.20, 'r'), (1.25, 'c'), (1.3, 'm'), (1.35, 'y'), (1.40, 'k'), (1.45, 'b')]

        for gamma in gammas:
            dimensionless_polytropic_solutions(gamma[0])

        gamma_loopToPlot(gammas, T)

        slider = plt.axes([0.2, 0.05, 0.6, 0.1])
        temp_slider = Slider(ax= slider, label= 'Temperature:', valmin = 0.8, valmax= 8, valinit= T, valstep= 0.1)

        def update(val):
            current_temp = temp_slider.val * 1e6
            gamma_loopToPlot(gammas, current_temp)
            fig.canvas.draw_idle()

        temp_slider.on_changed(update)
        plt.show()

        print("Plotting Temperature profiles")

        plt.figure(figsize = (10,8))

        for gamma in gammas:
            X, Y = saved_data[gamma[0]]
            if X is None or Y is None:
                continue
            # (x^2 y)^(1-gamma) = (rho/rho_c)^(gamma-1)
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

    else:
        print("Either you would like to see how gamma and temperature change critical radius (for all stars)")
        print(" Or you entered an Invalid Input. If Invalid Input: Please Try Again, if not, type 1 below")
        want = input("Type 1 for critical radius relationship graph for our solarsystem or 0 for the relationship for all stars: ")

        if int(want) == 1:
            print("This relationship is heavily used in the calculations of the dimenionalized 3D and 2D plots")

            g_vals = np.linspace(1.0, 1.5, 100)
            T_vals = np.linspace(0.8e6, 8e6, 100)
            g, T_0 = np.meshgrid(g_vals, T_vals)

            # FIXME: misplaced parenthesis, see README 'Known issues'
            r_c = (G * M_s * mu * m_p * R_s * (5 - (3 * g))) / (4 * g * k_B * T_0 * R_s) - (4 * G * M_s * m_p * mu * (g - 1))

            # hide critical radii below the surface or above 6e9 m
            r_c_clipped = np.ma.masked_where((r_c < R_s) | (r_c > 6e9), r_c)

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

else:
    print("Invalid input. Please Try Again")
