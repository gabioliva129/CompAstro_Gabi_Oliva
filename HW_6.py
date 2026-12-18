###  HW6 – Space Garbage
###  Gabi Oliva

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
# the four first-order differential equations
def equations(u):
    x, y, vx, vy = u

    ax = -G * M * x / ((x ** 2 + y ** 2) * np.sqrt((x ** 2 + y ** 2) + (L ** 2 / 4)))
    ay = -G * M * y / ((x ** 2 + y ** 2) * np.sqrt((x ** 2 + y ** 2) + (L ** 2 / 4)))

    return np.array([vx, vy, ax, ay])

# initializing animation
def init():
    trail.set_data([], [])
    ball.set_data([], [])
    time_text.set_text('')
    return trail, ball, time_text


# updating animation every frame
def update(frame):
    trail.set_data(x[:frame + 1], y[:frame + 1])  # orbit
    ball.set_data([x[frame]], [y[frame]])    # ball bearing
    time_text.set_text(f'Time = {t[frame]:.2f}')   # time
    return trail, ball, time_text


#########################################################################################
if __name__ == "__main__":
    ########## IMPORTS ##########
    import numpy as np
    import matplotlib.pyplot as plt
    import argparse
    from matplotlib.animation import FuncAnimation

    ########## ARGPARSE ##########
    parser = argparse.ArgumentParser(prog='Motion of Point Mass around a Weighted Rod in Space',
                                     description="Simulates the motion that a ball bearing would take while orbiting around the center of a weighted rod while in space.")
    parser.add_argument("--rod_mass",
                        type=int,
                        default=10.0,  # meters
                        help="Type = Integer. The mass of the rod. Default value: 10.0 kg.")
    parser.add_argument("--rod_length",
                        type=int,
                        default=2.0,  # meters
                        help="Type = Integer. The length of the rod. Default value: 2.0 meters")
    parser.add_argument("--time",
                        type=int,
                        default=10.0,  # seconds
                        help="Type = Integer. The amount of time that the simulated motion will run for. Default value: 10.0 seconds.")
    parser.add_argument("--animation",
                        action= "store_true",
                        help="If called when running the file, it will display an animation of the ball bearing's orbit around the rod over time.")
    args = parser.parse_args()

    ########## CALLING THE FUNCTIONS ##########
    # constants
    G = 1.0
    M = args.rod_mass
    L = args.rod_length

    # initial conditions -- pos = (1,0), velocity = (0,0)
    x0 = 1.0
    y0 = 0.0
    vx0 = 0.0
    vy0 = 1.0

    # time interval
    t_start = 0.0
    t_end = args.time
    h = 0.001

    N = int((t_end - t_start) / h)     # number of time steps  -- let it adjust with changes in time value
    t = np.linspace(t_start, t_end, N + 1)   # setting up time array

    # empty solution arrays
    x = np.zeros(N + 1)
    y = np.zeros(N + 1)
    vx = np.zeros(N + 1)
    vy = np.zeros(N + 1)

    # adding initial values into our empty solution arrays
    x[0] = x0
    y[0] = y0
    vx[0] = vx0
    vy[0] = vy0

    # going through 4th-order Runge-Kutta method
    for i in range(N):

        u = np.array([x[i], y[i], vx[i], vy[i]])

        k1 = equations(u)
        k2 = equations(u + 0.5 * h * k1)
        k3 = equations(u + 0.5 * h * k2)
        k4 = equations(u + h * k3)

        u_next = u + (h / 6.0) * (k1 + 2*k2 + 2*k3 + k4)

        x[i+1] = u_next[0]
        y[i+1] = u_next[1]
        vx[i+1] = u_next[2]
        vy[i+1] = u_next[3]


    # plotting the orbit on x-y plane!
    plt.figure(figsize=(8, 8))
    plt.plot(x, y, color='deepskyblue', label='Ball Bearing Orbit')
    plt.scatter(0, 0, color='red', s=100, linewidths=6, marker='x', label='Rod Center',zorder=3)
    plt.scatter(x0, y0, color='mediumblue', s=120,label='Initial Position',zorder=3)
    plt.xlabel('x position')
    plt.ylabel('y position')

    box_style = dict(boxstyle='round', facecolor='deepskyblue', alpha=0.2)
    plt.text(
        0.05, 0.95,f'Time: {args.time} s\nRod Mass: {args.rod_mass} kg\nRod Length: {args.rod_length} m',
        transform=plt.gca().transAxes, fontsize=12,
        verticalalignment='top', bbox=box_style)

    plt.title('Orbit of a Ball Bearing around a Massive Rod: RK4 Method')
    plt.grid(alpha=0.5)
    plt.legend()
    plt.show()

    ########## ANIMATION ##########
    if args.animation:
        fig, ax = plt.subplots(figsize=(8, 8))

        # plot boundaries
        ax.set_xlim(min(x) * 1.1, max(x) * 1.1)
        ax.set_ylim(min(y) * 1.1, max(y) * 1.1)

        ax.set_xlabel('x')
        ax.set_ylabel('y')
        ax.set_title('Animated Orbit of a Ball Bearing: RK4 Method')
        ax.grid(alpha=0.5)

        ax.plot(0, 0, color='red', marker='x', markersize=10, label='Rod center')

        # creating an empty line for the orbit trail
        trail, = ax.plot([], [], color='deepskyblue', label='Orbit', linewidth=1.5)

        # creating the ball bearing
        ball, = ax.plot([], [], color='mediumblue', marker='o',markersize=8, label='Ball bearing')

        time_text = ax.text(0.02, 0.95, '', transform=ax.transAxes)    # display current time

        ax.legend()

        # creating/calling/running animation
        ani = FuncAnimation(fig,update,
            frames=range(0, N + 1, 10),
            init_func=init,
            interval=20,
            blit=True)

        plt.show()

