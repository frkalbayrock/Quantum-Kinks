!---Lattice Parameters
double precision , parameter :: dx = 0.4d0
double precision , parameter :: dt = dx/50.0d0
double precision , parameter :: r = (dt)/(dx**2)
integer , parameter :: N = 1000
integer , parameter :: lx = -N/2+1 , rx=N/2
integer , parameter :: time_steps = 28000!<---- number of time steps.
!---Couplings
double precision ,parameter :: lambda = 1.0d0, eta = 1.0d0
double precision ,parameter :: alpha = 0.50d0
double precision ,parameter :: beta = 0.50d0
!---Masses
double precision, parameter :: mphi = sqrt(lambda * eta**2) !Mass of the fluctuation
double precision, parameter :: mpsi = 1.0d0
double precision, parameter :: mrho = 1.0d0
!---Mischellenous
double precision, parameter :: L = dx*N
double precision , parameter :: Pi = 4.*atan(1.,1.)
!--Data Recorder
integer, parameter :: nsnaps = 200     !Number of snapshots
!integer :: timeInterval=0                     !interval = int(time_steps/nsnaps)
                                        !Kac tanede bir kayit alacagimizi belirliyor
                                        !We don't calculate here because it may not be an integer
                                        !Also nsnaps might be bigger than time_steps which is a problem
!--Kink Spotter Initial Parameters
double precision, parameter :: threshold_initial = -0.5d0
integer, parameter :: xjTrigger_initial = lx
double precision, parameter :: fMin_initial = 1.0d0