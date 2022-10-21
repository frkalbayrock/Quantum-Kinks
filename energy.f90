subroutine energy(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,totalE)!,zREN,dzdtREN,meanphisqINFREN)!!change!!

!This subroutine calculates the total energy of 
!our system of three(psi\phi+rho) fields according to the Hamiltonian

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt, dphidx, psi, dpsidt, dpsidx
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt 
integer :: j,k,nnl,nnr
double precision :: intEZ, gEZ, kEZ, pEZ, kEF, gEF, pEF, intEF
double precision :: classicalEF , quantumEZ, sumE, totalE
double precision , dimension(lx:rx) ::  meanphiSqINF                  !<phi_q^2> at t=0 used for renormalization  

!!TESTING
double precision :: kEphi,kEpsi ,gEphi,gEpsi, pEphi,pEpsi, totalEphi,totalEpsi, totalZE
double precision :: totalPEphi, totalKEphi,totalGEphi
double precision :: totalPEpsi, totalKEpsi,totalGEpsi
double precision :: EDphi, EDpsi
double precision , dimension(2,lx:rx,lx:rx,0:1) :: zREN, dzdtREN
double precision , dimension(lx:rx) :: meanphiSqINFREN
double precision :: gEZREN, kEZREN, pEZREN

!Total respective energies
open(file='data/energies/energyPHI.dat',unit=1901)
open(file='data/energies/energyPSII.dat',unit=1902)
open(file='data/energies/phiPotenergy.dat',unit=1903)
open(file='data/energies/phiKinenergy.dat',unit=1904)
open(file='data/energies/phiGradenergy.dat',unit=1905)
open(file='data/energies/psiPotenergy.dat',unit=1906)
open(file='data/energies/psiKinenergy.dat',unit=1907)
open(file='data/energies/psiGradenergy.dat',unit=1908)
open(file='data/energies/energyZ.dat',unit=1909)

!Energy densities
open(file='data/energies/phi-ED.dat',unit=1951)
open(file='data/energies/psi-ED.dat',unit=1952)
open(file='data/energies/Z-ED.dat',unit=1953)
!!TESTING

!Initialize energy densities and energy
kEF = 0.
gEF = 0.
pEF = 0.
intEF=0.
classicalEF = 0.
quantumEZ = 0.
sumE = 0.
totalE = 0.
totalEphi=0.
totalEpsi=0.
totalZE=0.
totalPEphi=0.
totalKEphi=0.
totalGEphi=0.
totalKEpsi=0.
totalPEpsi=0.
totalGEpsi=0.
!!
EDphi=0.
EDpsi=0.
!!

do j=lx,rx
    ! call derivative(j,0,phi,dphidx) 
    ! call derivative(j,0,psi,dpsidx)
    call pbc(j,nnl,nnr)

    !Kinetic energy density of phi and psi 
    kEF = ( (dphidt(j,0))**2. + (dpsidt(j,0))**2. )/2.
    !Gradient energy density of phi and psi
    dphidx(j,0) = (phi(nnr,0) - phi(j,0))/dx 
    dpsidx(j,0) = (psi(nnr,0) - psi(j,0))/dx 
    gEF = ( (dphidx(j,0))**2. + (dpsidx(j,0))**2. )/2.
    !Potential energy density of phi and psi 
    pEF = (-(mphi*phi(j,0))**2. + (mpsi*psi(j,0))**2.)/2. + (lambda*(phi(j,0))**4.)/4. & 
            +(lambda*eta**4.)/4.
    !Interaction energy density of phi and psi 
    intEF = 0.
    !Total classical energy density (phi,psi)
    classicalEF = kEF + gEF + pEF + intEF




    !!TESTING!!
    !PHI
    kEphi = ((dphidt(j,0))**2.)/2
    gEphi = ((dphidx(j,0))**2.)/2
    ! pEphi = (-(mphi*phi(j,0))**2.)/2 +(lambda*(phi(j,0))**4.)/4. +(lambda*eta**4.)/4.
    pEphi = ( lambda*(phi(j,0)**2 - eta**2)**2 )/4

    EDphi = kephi + gEphi + pEphi !phi energy density
    totalEphi = totalEphi +  dx*(EDphi)
    totalPEphi = totalPEphi + dx*(pEphi)
    totalKEphi = totalKEphi + dx*(kEphi)
    totalGEphi = totalGEphi + dx*(gEphi)
    ! Write phi energy density 
    write(1951,*)EDphi

    !PSI
    kEpsi = ((dpsidt(j,0))**2. )/2.
    gEpsi = ((dpsidx(j,0))**2. )/2.
    pEpsi = ((mpsi*psi(j,0))**2.)/2.

    EDpsi = kEpsi + pEpsi + gEpsi !psi energy density
    totalEpsi = totalEpsi + dx*(EDpsi)
    totalKEpsi = totalKEpsi + dx*(kEpsi)
    totalPEpsi = totalPEpsi + dx*(pEpsi)
    totalGEpsi = totalGEpsi + dx*(gEpsi)
    ! Write psi energy density 
    write(1952,*)EDpsi
    !!TESTING!!




    !Initialize energy density of Z
    kEZ = 0.
    gEZ = 0.
    pEZ = 0.
    intEZ=0.
    do k=lx,rx
        !Kinetic energy density of  Z 
        kEZ = kEZ + (dzdt(1,j,k,0)**2. + dzdt(2,j,k,0)**2.)/2.
        !Gradient energy density of  Z 
        gEZ = gEZ + (   ( (z(1,nnr,k,0)-z(1,j,k,0))/dx )**2. &
                      + ( (z(2,nnr,k,0)-z(2,j,k,0))/dx )**2. )/2.          
        !Potential energy density of Z 
        pEZ = pEZ + ( mrho**2. * ( z(1,j,k,0)**2. + z(2,j,k,0)**2. ) )/2. 
        !Interaction energy density of  Z-phi, Z-psi 
        intEZ = intEZ + (alpha/2.*phi(j,0)**2. + beta/2.*psi(j,0)**2.)&
                            *( z(1,j,k,0)**2. + z(2,j,k,0)**2. )          
    enddo

    !Renormalization 
    intEZ = intEZ - (alpha/2.*phi(j,0)**2. + beta/2.*psi(j,0)**2.)*meanphiSqINF(j)
        
    ! !!TESTING!!
    ! !Initialize energy density of Z
    ! kEZREN = 0.
    ! gEZREN = 0.
    ! pEZREN = 0.
    ! do k=lx,rx
    !     !Kinetic energy density of  Z 
    !     kEZREN = kEZREN + (dzdtREN(1,j,k,0)**2. + dzdtREN(2,j,k,0)**2.)/2.
    !     !Gradient energy density of  Z 
    !     gEZREN = gEZREN + (   ( (zREN(1,nnr,k,0)-zREN(1,j,k,0))/dx )**2. &
    !                   + ( (zREN(2,nnr,k,0)-zREN(2,j,k,0))/dx )**2. )/2.          
    !     !Potential energy density of Z 
    !     pEZREN = pEZREN + ( mrho**2. * ( zREN(1,j,k,0)**2. + zREN(2,j,k,0)**2. ) )/2.         
    ! enddo
    ! !!TESTING!!




    !Total energy density of Z along with interactions
    quantumEZ = (kEZ + gEZ + pEZ + intEZ)/dx**2      !<--Overall 1/dx^2 factor added here

    ! !!ANOTHER TESTING!!
    ! !!Second Renormalization
    ! quantumEZ = quantumEZ - (kEZREN+gEZREN+pEZREN)/dx**2
    ! !!

    !! Write Z energy density and total Z-energy
    write(1953,*)quantumEZ
    totalZE = totalZE + dx*quantumEZ
    !!

    !Total energy density
    sumE =  classicalEF + quantumEZ

    !Total energy integral
    totalE = totalE + dx*sumE

enddo
! print*,"TOTAL ENERGY: ",totalE
!!
write(1901,*)totalEphi
write(1902,*)totalEpsi
write(1903,*)totalPEphi
write(1904,*)totalKEphi
write(1905,*)totalGEphi
write(1906,*)totalPEpsi
write(1907,*)totalKEpsi
write(1908,*)totalGEpsi
write(1909,*)totalZE
!!



return 
end