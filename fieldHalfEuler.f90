subroutine fieldHalfStepEuler(t,phi,dphidt,psi,dpsidt,z,dzdt)!,meanphiSqINF)

!This subroutine initiates the Leap Frog engine
!The first iteration includes only a Half-Step Euler 
!to midpoint time step (n+1/2) of the field values.
!Subroutine takes the field values from the present time step 
!and evolves them to the midpoint time step using Half-Step Euler method.

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt , psi, dpsidt  !Fields and their time and space derivatives
! double precision , dimension(lx:rx)     :: phiFlux, psiFlux
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt
! double precision , dimension(2,lx:rx,lx:rx) :: zflux
! double precision , dimension(lx:rx) ::  meanphiSqINF                 !<phi_q^2> at t=0 used for renormalization
integer :: j,k,t



do j=lx,rx

    psi(j,1) = psi(j,t) + dt/2.*( dpsidt(j,t) )            !psi-(n+1/2)
    phi(j,1) = phi(j,t) + dt/2.*( dphidt(j,t) )            !phi-(n+1/2)

    do k=lx,rx
        z(1,j,k,1) = z(1,j,k,t) + dt/2.*( dzdt(1,j,k,t) )     !Z_real-(n+1/2)
        z(2,j,k,1) = z(2,j,k,t) + dt/2.*( dzdt(2,j,k,t) )     !Z_imag-(n+1/2)
    enddo

enddo



return 
end