subroutine fieldLeap(phi,dphidt,psi,dpsidt,z,dzdt,secondLeap,meanphiSqINF)

!This subroutine continues the next steps of the Crank Nicolson engine.
!After Euler step from the first iteration we reach a half step bar(1) values.     
!This subroutine takes bar(1) field values and calculates bar(2) fied values
!or calculates the next time step values of the field. 
!The first call of this  subroutine calculates tilde(2) and 
!then using average half step bar(2) values. 
!Second time it is called it only does an Euler step using bar(2) values
!and skips the average half step to achieve next time step field values.
!A logical variable (secondLeap) is used to determine 
!which leap are we at; first or second which needs to be given as a variable to this subroutine.
!!Do not forget to give secondLeap identifier to this subroutine.
!!Temporary variables are used because of the nature of the calculation;
!!If there are more than one field, at a certain step, all have to use the values from previous step
!!thus if the new values of a field are stored in the same variables 
!!then the following lines would be calculated at these new values, thus the temp variable requirement.

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt , psi, dpsidt  !Fields and their time and space derivatives
double precision , dimension(lx:rx,1) :: phiTemp, dphidtTemp , psiTemp, dpsidtTemp  !Fields and their time and space derivatives
double precision , dimension(lx:rx)     :: phiFlux, psiFlux
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt
double precision , dimension(2,lx:rx,lx:rx,1) :: zTemp, dzdtTemp
double precision , dimension(2,lx:rx,lx:rx) :: zflux
double precision , dimension(lx:rx) :: meanphiSqINF
integer :: j,k
logical :: secondLeap
!!TESTING!
double precision :: meanphiSq 


do j=lx,rx
    
    call fieldFlux(j,1,phi,phiFlux,psi,psiFlux,z,zflux,meanphiSqINF)

    dpsidt(j,1) = dpsidt(j,0) + dt*( psiFlux(j) )       !dpsidt-(n+1)
    dphidt(j,1) = dphidt(j,0) + dt*( phiFlux(j) )       !dphidt-(n+1)
    
    do k=lx,rx
        dzdt(1,j,k,1) = dzdt(1,j,k,0) + dt*( zflux(1,j,k) ) !d(Z_real)dt-(n+1)
        dzdt(2,j,k,1) = dzdt(2,j,k,0) + dt*( zflux(2,j,k) ) !d(Z_imag)dt-(n+1)
    enddo

enddo


return 
end