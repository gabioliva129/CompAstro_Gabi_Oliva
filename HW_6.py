###  HW6 – Space Garbage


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
# Hence one finds that the equations of motion for the position (x,y) of the ball bearing in the xy-plane are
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





#########################################################################################
if __name__ == "__main__":
    ## IMPORTS

    ## ARGPARSE

    ## CALLING THE FUNCTIONS

    pass