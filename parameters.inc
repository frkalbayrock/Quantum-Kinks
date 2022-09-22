double precision , parameter :: dx = 0.4d0
double precision , parameter :: dt = dx/50.0d0
double precision , parameter :: r = (dt)/(dx**2)
integer , parameter :: N = 150
integer , parameter :: lx = -N/2+1 , rx=N/2
integer , parameter :: time_steps = 2500!<---- number of time steps.
double precision ,parameter :: alpha = 0.00d0, lambda = 0.5, eta = 1.0
double precision, parameter :: mphi = sqrt(lambda * eta**2) !Mass of the fluctuation
double precision, parameter :: mpsi = 0
double precision, parameter :: L = dx*N
double precision , parameter :: Pi = 4.*atan(1.,1.)
