###  HW6 – Space Garbage
###  DUE 12/15/26


# A heavy steel rod and a spherical ball-bearing, discarded by a passing spaceship, are
# floating in zero gravity and the ball bearing is orbiting around the rod under the effect
# of its gravitational pull.

# For simplicity, we will assume that the rod is of negligible cross-section and heavy
# enough that it doesn’t move significantly, and that the ball bearing is orbiting around
# the rod’s mid-point in a plane perpendicular to the rod.


# ------ PART A: -------
# Treating the rod as a line of mass M and length L and the ball bearing as a point of
# mass m, convince yourself that the attractive force F felt by the ball bearing in the
# direction toward the center of the rod is give by of
# F = \frac{GMm}{\sqrt{(x^2 + y^2)(x^2 + y^2 + \frac{1}{4}L^2)}}.
# Hence, one finds that the equations of motion for the position (x,y) of the ball bearing in the xy-plane are
# \frac{d^2 x}{dt^2} = -GM \frac{x}{r^2\sqrt{r^2 + \frac{1}{4}L^2}}  \, \, \, \frac{d^2 y}{dt^2} = -GM \frac{y}{r^2\sqrt{r^2 + \frac{1}{4}L^2}}
# where r = \sqrt{x^2 + y^2}.


# ------ PART B: -------
# Convert these two second-order equations into four first-order equations. Then working
# in units of G = 1, write a program to solve for M=10, L=2 and initial conditions
# (x,y) = (1,0) with a velocity of +1 in the y direction. Calculate the orbit from
# t=0 to t=10 and make a plot of it, meaning a plot of y against x. You should find
# that the ball bearing does not orbit in a circle or an ellipse as a planet does,
# but has a precessing orbit, which arises because the attractive force is not 1/r2 as
# it is for the Sun.
#########################################################################################
#########################################################################################

## FUNCTIONS!!


# THINGS TO ARGPARSE:
#   - Mass M,  Length L,  Time t_end
#########################################################################################
"""
def equations(t, u):
    x, y, vx, vy = u

    ax = -G * M * x / ( (x**2 + y**2) *  np.sqrt((x**2 + y**2) + L**2 / 4))
    ay = -G * M * y / ( (x**2 + y**2) *  np.sqrt((x**2 + y**2) + L**2 / 4))

    # Return derivatives
    return [vx, vy, ax, ay]




#### PUT ALL OF THIS IN ONE FUNCTION
# initial parameters:
G = 1.0
M = 10.0
L = 2.0

x0 = 1.0
y0 = 0.0
vx0 = 0.0
vy0 = 1.0
initial_conditions = [x0, y0, vx0, vy0]


t_start = 0.0
t_end = 10.0


# Times at which we want the solution
t_eval = np.linspace(t_start, t_end, 200 * t_end)


# ---------------------------------------
# 5. Numerically solve the ODEs
# ---------------------------------------

solution = solve_ivp(
    equations,
    (t_start, t_end),
    initial_conditions,
    method='RK45',
    t_eval=t_eval,
    rtol=1e-9,
    atol=1e-11
)

# Check whether integration succeeded
if not solution.success:
    raise RuntimeError(solution.message)

# Extract numerical solutions
x = solution.y[0]
y = solution.y[1]

vx = solution.y[2]
vy = solution.y[3]


# ---------------------------------------
# 6. Plot the orbit
# ---------------------------------------

plt.figure(figsize=(8, 8))

plt.plot(x, y, color='blue',
         linewidth=1.5, label='Ball-bearing orbit')

# Mark the initial position
plt.scatter(x0, y0, color='green',
            s=70, label='Initial position', zorder=3)

# Mark the rod's midpoint
plt.scatter(0, 0, color='red',
            s=100, marker='x', label='Rod midpoint', zorder=3)

plt.xlabel('x position')
plt.ylabel('y position')

plt.title('Orbit of a Ball-Bearing Around a Massive Rod')

plt.axis('equal')
plt.grid(True)
plt.legend()

plt.show()

def v_x(x,y):

"""


#########################################################################################
if __name__ == "__main__":
    ########## IMPORTS ##########
    import numpy as np
    import matplotlib.pyplot as plt
    from scipy.integrate import solve_ivp

    ########## ARGPARSE ##########


    ########## CALLING THE FUNCTIONS ##########


    # ==========================================
    # 1. Physical parameters
    # ==========================================

    G = 1.0
    M = 10.0
    L = 2.0


    # ==========================================
    # 2. Define the differential equations
    # ==========================================



    def equations(t, u):
        x, y, vx, vy = u

        ax = -G * M * x / ((x ** 2 + y ** 2) * np.sqrt((x ** 2 + y ** 2) + L ** 2 / 4))
        ay = -G * M * y / ((x ** 2 + y ** 2) * np.sqrt((x ** 2 + y ** 2) + L ** 2 / 4))

        return np.array([vx, vy, ax, ay])



    # ==========================================
    # 3. One Dormand-Prince RK45 step
    # ==========================================

    def rk45_step(t, u, h):

        k1 = equations(t, u)

        k2 = equations(t + h / 5,    u + h * (k1 / 5))

        k3 = equations(t + 3 * h / 10,    u + h * (3 * k1 / 40 + 9 * k2 / 40))

        k4 = equations(t + 4 * h / 5,     u + h * (44 * k1 / 45 - 56 * k2 / 15 + 32 * k3 / 9))

        k5 = equations(t + 8 * h / 9,
                    u + h * (
                    19372 * k1 / 6561
                    - 25360 * k2 / 2187
                    + 64448 * k3 / 6561
                    - 212 * k4 / 729))

        k6 = equations(t + h,
                    u + h * (
                    9017 * k1 / 3168
                    - 355 * k2 / 33
                    + 46732 * k3 / 5247
                    + 49 * k4 / 176
                    - 5103 * k5 / 18656))

        # Fifth-order solution
        u5 = u + h * (
                35 * k1 / 384
                + 500 * k3 / 1113
                + 125 * k4 / 192
                - 2187 * k5 / 6784
                + 11 * k6 / 84)

        # Seventh slope
        k7 = equations(t + h, u5)

        # Fourth-order solution
        u4 = u + h * (5179 * k1 / 57600
                + 7571 * k3 / 16695
                + 393 * k4 / 640
                - 92097 * k5 / 339200
                + 187 * k6 / 2100
                + k7 / 40)

        # Difference gives error estimate
        error = u5 - u4

        return u5, error


    # ==========================================
    # 4. Adaptive RK45 integration
    # ==========================================

    t = 0.0
    t_final = 10.0

    u = np.array([1.0, 0.0, 0.0, 1.0])

    h = 0.01

    atol = 1e-11
    rtol = 1e-9

    safety = 0.9

    minimum_factor = 0.2
    maximum_factor = 10.0

    times = [t]
    states = [u.copy()]

    accepted_steps = 0
    rejected_steps = 0

    while t < t_final:

        # Ensure we do not exceed the final time
        h = min(h, t_final - t)

        # Calculate RK45 estimates
        u_new, error = rk45_step(t, u, h)

        # Calculate scaled error
        scale = atol + rtol * np.maximum(
            np.abs(u),
            np.abs(u_new)
        )

        E = np.sqrt(np.mean((error / scale) ** 2))

        # Determine whether to accept the step
        if E <= 1.0:

            # Accept the step
            t = t + h
            u = u_new

            times.append(t)
            states.append(u.copy())

            accepted_steps += 1

        else:

            # Reject the step
            rejected_steps += 1

        # Calculate the new step size
        if E == 0:
            factor = maximum_factor
        else:
            factor = safety * E ** (-1 / 5)

        factor = np.clip(
            factor,
            minimum_factor,
            maximum_factor
        )

        h = h * factor

        if h < 1e-14:
            raise RuntimeError("Step size became too small")

    # ==========================================
    # 5. Extract numerical results
    # ==========================================

    times = np.array(times)
    states = np.array(states)

    x = states[:, 0]
    y = states[:, 1]

    vx = states[:, 2]
    vy = states[:, 3]

    # ==========================================
    # 6. Plot orbit
    # ==========================================

    plt.figure(figsize=(8, 8))

    plt.plot(x, y, color='blue', label='Orbit')

    plt.scatter(0, 0, color='red',
                marker='x', s=100, label='Rod midpoint')

    plt.scatter(x[0], y[0], color='green',
                s=70, label='Initial position')

    plt.xlabel('x')
    plt.ylabel('y')

    plt.title('Orbit using our own RK45 solver')

    plt.axis('equal')
    plt.grid()
    plt.legend()

    plt.show()

    # ==========================================
    # 7. Print integration statistics
    # ==========================================

    print("Time Elapsed:", times[-1])
    print("Accepted steps:", accepted_steps)
    print("Rejected steps:", rejected_steps)

    # Check angular momentum conservation
    angular_momentum = x * vy - y * vx

    print("Maximum angular momentum deviation:", np.max(np.abs(angular_momentum - angular_momentum[0])))