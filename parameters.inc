!---Lattice Parameters
double precision , parameter :: dx = 0.4d0
double precision , parameter :: dt = dx/50.0d0
double precision , parameter :: r = (dt)/(dx**2)
integer , parameter :: N = 250
integer , parameter :: lx = -N/2+1 , rx=N/2
integer , parameter :: time_steps = 25000!<---- number of time steps.
!---Couplings
double precision ,parameter :: lambda = 1.0, eta = 1.0
double precision ,parameter :: alpha = 0!0.50d0
double precision ,parameter :: beta = 0!0.50d0
!---Masses
double precision, parameter :: mphi = sqrt(lambda * eta**2) !Mass of the fluctuation
double precision, parameter :: mpsi = 0!1.0
double precision, parameter :: mrho = 1.0
!---Mischellenous
double precision, parameter :: L = dx*N
double precision , parameter :: Pi = 4.*atan(1.,1.)
