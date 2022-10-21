program photonkink
implicit none
!============================================================================!
!~~~~======================== Initial conditions ========================~~~~!
!============================================================================!
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt, psi, dpsidt  !Fields and their time and space derivatives
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt           !CQC matrices related to the quantum field
double precision , dimension(lx:rx) ::  meanphiSqINF                 !<phi_q^2> at t=0 used for renormalization
integer :: j,k, t
integer :: zero_counter
integer :: t1,t2,rate          !CPU TIMER TESTING
logical :: secondLeap 
double precision :: totalE
!!TESTING!
double precision , dimension(2,lx:rx,lx:rx,0:1) :: zREN, dzdtREN      
double precision , dimension(lx:rx,lx:rx) :: S_omgREN, invS_omgREN
double precision , dimension(lx:rx)     ::  meanphiSqINFREN    
!!
double precision :: meanphiSq
open(file='renorm2point.dat', unit=1001)
!!




call system_clock(count_rate=rate)

call system_clock(count=t1)
!OPEN FILES
open(file = 'data/phi.dat', unit = 1)
open(file = 'data/psi.dat', unit = 2)
open(file = 'data/energy.dat', unit = 3)
open(file = 'data/info.dat',unit = 4)
! open(file = 'data/dphidt.dat', unit = 5)
open(file = 'data/initial configuration_phi.dat', unit = 20)
open(file = 'data/initial configuration_psi.dat', unit = 21)


!--Write Info For Graphs--!
write(4,*) lx               !left hand of the discrete space
write(4,*) rx               !right hand of the discrete space
write(4,*) dx               !lattice spacing
write(4,*) time_steps       !Number of time steps
write(4,*) dt               !Time spacing
!--Print Info on Terminal--!
print*,"Number of lattice points:",N
print*,"Size of lattice:",L
print*,"Lattice Spacing dx:",dx
print*,"Time Spacing dt:",dt
print*,"Number of time steps:",time_steps


!============================================================================!
!~~~~========================== The main part ===========================~~~~!
!============================================================================!


!~~~INITIAL VALUES~~~!  
call initialConditions(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,zREN,dzdtREN,meanphiSqINFREN)!!change!!

!Initial total energy of the system
call energy(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,totalE,zREN,dzdtREN,meanphiSqINFREN)!!change!!
write(3,*)totalE

!!TESTING -checking renormalized exp value: <rho^2>-<rho^2>_0
do j=lx,rx
    meanphiSq=0.0
    do k=lx,rx
        meanphiSq = meanphiSq + z(1,j,k,0)**2 + z(2,j,k,0)**2      
    enddo
    write(1001,*)(meanphiSq - meanphiSqINF(j))/dx**2
    ! write(1001,*) meanphiSqINF(j)
    ! !!
    ! if(j.eq.lx+1.OR.j.eq.rx)then
    !     print*,"ANAN"
    !     print*,meanphiSqINF(j)
    ! endif
    ! !!
    ! write(1001,*)"x-coord:",j,"renorm",meanphiSq - meanphiSqINF(j)
    
    ! if(j.eq.lx+1) then
    !     print*,"actual:",meanphiSq
    !     print*,"factor",meanphiSqINF(j)
    ! endif
enddo
!!

!~~~~~~~~~~~~~~~~~~~~~~TIME EVOLUTION~~~~~~~~~~~~~~~~~~~~~!
! do t=1,time_steps

!     !--New Iteration Scheme
!     secondLeap=.False.
!     !~~~~~~~First Iteration~~~~~~~!
!     call fieldEuler(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF)
!     !call fieldAverageHalfStep(phi,dphidt,psi,dpsidt)
!     ! !~~~~~~~Second Iteration~~~~~~~!
!     call fieldLeap(phi,dphidt,psi,dpsidt,z,dzdt,secondLeap,meanphiSqINF)
!     !call fieldAverageHalfStep(phi,dphidt,psi,dpsidt)
!     ! !~~~~~~~Last Step of Crank-Nicolson + Finding Phi~~~~~~~!
!     secondLeap = .True.
!     call fieldLeap(phi,dphidt,psi,dpsidt,z,dzdt,secondLeap,meanphiSqINF) 


    
    
!     !~~update for the next time step~~!
!     do j=lx,rx
         
!         psi(j,0) = psi(j,1)
!         phi(j,0) = phi(j,1)
!         dpsidt(j,0) = dpsidt(j,1)
!         dphidt(j,0) = dphidt(j,1)
!         do k=lx,rx
!             z(1,j,k,0) = z(1,j,k,1)
!             z(2,j,k,0) = z(2,j,k,1)
!             dzdt(1,j,k,0) = dzdt(1,j,k,1)
!             dzdt(2,j,k,0) = dzdt(2,j,k,1)
!         enddo

!         write(1,*) phi(j,1)
!         write(2,*) psi(j,1)
!         ! write(5,*) dphidt(j,1)

!     enddo

!     !~~~ Energy Calculation ~~~!
!     call energy(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,totalE)
!     write(3,*)totalE

!     !---Testing finding zeros---!
!     ! call find_zeros(phi,zero_counter)

! enddo 


close(unit=1)
close(unit=2)
close(unit=3)
close(unit=4)
! close(unit=5)
close(unit=20)
close(unit=21)
!!
close(1001)

call system_clock(count=t2)
print*, 'cpu time:  ', real(t2-t1)/real(rate)

end program