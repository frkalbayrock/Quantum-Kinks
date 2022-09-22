subroutine fieldAverageHalfStep(phi,dphidt,psi,dpsidt)

!This subroutine calculates 

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt , psi, dpsidt  !Fields and their time and space derivatives
double precision , dimension(lx:rx,1) :: phiTemp, dphidtTemp , psiTemp, dpsidtTemp  !Fields and their time and space derivatives
integer :: j



do j=lx,rx

    dpsidt(j,1) = ( dpsidt(j,0) + dpsidt(j,1) )/2         !dpsidt-bar(2)
    psi(j,1)    = (psi(j,0) + psi(j,1))/2                 !psi-bar(2)
    dphidt(j,1) = ( dphidt(j,0) + dphidt(j,1) )/2         !dphidt-Bar(2)
    phi(j,1)    = ( phi(j,0) + phi(j,1) )/2               !phi-Bar(2)
    
enddo


return 
end