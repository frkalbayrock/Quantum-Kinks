subroutine fieldEuler(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF)

!This subroutine initiates the Crank Nicolson engine
!The first iteration includes only an Euler step to a next time step
!Subroutine takes the field values from the present time step 
!and evolves them to next time step using Euler method.
!Next it calculates the average half step using the present time value and 
!the Euler evolved next time value.
!In the language of C.N. method, this subroutine gives 
!the tilde(1) and bar(1) values of the fields. 

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt , psi, dpsidt  !Fields and their time and space derivatives
double precision , dimension(lx:rx)     :: phiFlux, psiFlux
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt
double precision , dimension(2,lx:rx,lx:rx) :: zflux
double precision , dimension(lx:rx) ::  meanphiSqINF                 !<phi_q^2> at t=0 used for renormalization
integer :: j,k



do j=lx,rx

    call fieldFlux(j,0,phi,phiFlux,psi,psiFlux,z,zflux,meanphiSqINF)

    dpsidt(j,1) = dpsidt(j,0) + dt*( psiFlux(j) )       !dpsidt-Tilde(1)
    dphidt(j,1) = dphidt(j,0) + dt*( phiFlux(j) )       !dphidt-Tilde(1)
    psi(j,1) = psi(j,0) + dt*( dpsidt(j,0) )            !psi-Tilde(1)
    phi(j,1) = phi(j,0) + dt*( dphidt(j,0) )            !phi-Tilde(1)
    do k=lx,rx
        dzdt(1,j,k,1) = dzdt(1,j,k,0) + dt*( zflux(1,j,k) )
        dzdt(2,j,k,1) = dzdt(2,j,k,0) + dt*( zflux(2,j,k) )
        z(1,j,k,1) = z(1,j,k,0) + dt*( dzdt(1,j,k,0) )
        z(2,j,k,1) = z(2,j,k,0) + dt*( dzdt(2,j,k,0) )
    enddo

    !~~Average Half Step --> bar-values ~~! 
    dpsidt(j,1) = ( dpsidt(j,0) + dpsidt(j,1) )/2           !dpsidt-Bar(1)
    dphidt(j,1) = ( dphidt(j,0) + dphidt(j,1) )/2           !dphidt-Bar(1)
    psi(j,1) = ( psi(j,0) + psi(j,1) )/2                    !psi-Bar(1)
    phi(j,1) = ( phi(j,0) + phi(j,1) )/2                    !phi-Bar(1)
    do k=lx,rx
        dzdt(1,j,k,1) = ( dzdt(1,j,k,0) + dzdt(1,j,k,1) )/2 !dz1dt-bar(1)
        dzdt(2,j,k,1) = ( dzdt(2,j,k,0) + dzdt(2,j,k,1) )/2 !dz2dt-bar(1)
        z(1,j,k,1) = ( z(1,j,k,0) + z(1,j,k,1) )/2          !z1-bar(1)
        z(2,j,k,1) = ( z(2,j,k,0) + z(2,j,k,1) )/2          !z2-bar(1)
    enddo
    
enddo



return 
end