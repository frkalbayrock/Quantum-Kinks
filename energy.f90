subroutine energy(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,totalE)

!This subroutine calculates the total energy of 
!our system of three(psi\phi+rho) fields according to the Hamiltonian

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt, dphidx, psi, dpsidt, dpsidx
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt 
integer :: j,k,nnl,nnr
double precision :: intEZ, gEZ, gEZfwd, gEZbkd, kEZ, pEZ, kEF, gEF, pEF, intEF
double precision :: kEZREN, gEZREN, pEZREN
double precision :: classicalEF , quantumEZ, sumE, totalE
double precision , dimension(lx:rx) ::  meanphiSqINF                  !<phi_q^2> at t=0 used for renormalization
!!TESTING
double precision :: intPHiZ, intPSiZ
double precision :: quanPHiZ,quanPSiZ, quanFree

! !!Turn on only when necessary
double precision :: kEphi,kEpsi ,gEphi,gEpsi, pEphi,pEpsi, totalEphi,totalEpsi, totalZE!, intEpsi
double precision :: totalPEphi, totalKEphi,totalGEphi
double precision :: totalPEpsi, totalKEpsi,totalGEpsi
double precision :: EDphi, EDpsi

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

!!Turn on only when necessary
!Energy densities (must be closed at the end so there is no unnecessary data accumulation, if we only need at a certain time)
open(file='data/energies/phi-ED.dat',unit=1951)
open(file='data/energies/psi-ED.dat',unit=1952)
open(file='data/energies/Z-ED.dat',unit=1953)
!!TESTING
open(file='data/energies/PHiZ-ED.dat',unit=1961)
open(file='data/energies/PSiZ-ED.dat',unit=1962)
open(file='data/energies/interactionE1.dat',unit=1963)
open(file='data/energies/interactionE2.dat',unit=1964)
open(file='data/energies/quanFree.dat',unit=1965)
open(file='data/energies/phiZ-ed-nodynamicsZ.dat',unit=1966)
open(file='data/energies/psiZ-ed-nodynamicsZ.dat',unit=1967)


!------Initialize energy densities and energy------!

    !Classical fields densities
    kEF = 0.
    gEF = 0.
    pEF = 0.
    intEF=0.
    classicalEF = 0.
    !Quantum field density
    quantumEZ = 0.
    !Total energy density (classical+quantum)
    sumE = 0.
    !Total Energies
    totalE = 0.
    ! !!Turn on only when necessary
    ! !Separate energy/energy-densities for individual fields
    EDphi=0.
    EDpsi=0.
    totalZE=0.
    totalEphi=0.
    totalPEphi=0.
    totalKEphi=0.
    totalGEphi=0.
    totalEpsi=0.
    totalKEpsi=0.
    totalPEpsi=0.
    totalGEpsi=0.

do j=lx,rx
    ! call derivative(j,0,phi,dphidx) 
    ! call derivative(j,0,psi,dpsidx)
    call pbc(j,nnl,nnr)

    !-Kinetic energy density of phi and psi 
    kEF = ( (dphidt(j,0))**2. + (dpsidt(j,0))**2. )/2.
    !-Gradient energy density of phi and psi
    dphidx(j,0) = (phi(nnr,0) - phi(j,0))/dx 
    dpsidx(j,0) = (psi(nnr,0) - psi(j,0))/dx 
    gEF = ( (dphidx(j,0))**2. + (dpsidx(j,0))**2. )/2.
    !-Potential energy density of phi and psi 
    pEF = (-(mphi*phi(j,0))**2. + (mpsi*psi(j,0))**2.)/2. + (lambda*(phi(j,0))**4.)/4. & 
            +(lambda*eta**4.)/4.
    !-Interaction energy density of phi and psi 
    intEF = 0.
    !-Total classical energy density (phi,psi)
    classicalEF = kEF + gEF + pEF + intEF

    !----Initialize energy density of Z----!
        kEZ = 0.
        gEZ = 0.
        pEZ = 0.
        intEZ=0.
        !!TESTING
        intPHiZ=0
        intPSiZ=0
    do k=lx,rx
        !-Kinetic energy density of  Z 
        kEZ = kEZ + (dzdt(1,j,k,0)**2. + dzdt(2,j,k,0)**2.)/2.
        !-Gradient energy density of  Z 
        gEZfwd =  (   ( (z(1,nnr,k,0)-z(1,j,k,0))/dx )**2. &
                      + ( (z(2,nnr,k,0)-z(2,j,k,0))/dx )**2. )/2. 
        gEZbkd =  (   ( (z(1,j,k,0)-z(1,nnl,k,0))/dx )**2. &
                      + ( (z(2,j,k,0)-z(2,nnl,k,0))/dx )**2. )/2. 
        gEZ = gEZ + (gEZfwd + gEZbkd)/2.d0
        !-Potential energy density of Z 
        pEZ = pEZ + ( mrho**2. * ( z(1,j,k,0)**2. + z(2,j,k,0)**2. ) )/2. 
        !-Interaction energy density of  Z-phi, Z-psi 
        intEZ = intEZ + (alpha/2.*phi(j,0)**2. + beta/2.*psi(j,0)**2.)&
                            *( z(1,j,k,0)**2. + z(2,j,k,0)**2. )
        !!Getting individual interaction energies---TESTING
        intPHiZ= intPHiZ + alpha/2.*phi(j,0)**2*( z(1,j,k,0)**2. + z(2,j,k,0)**2. )
        intPSiZ= intPSiZ + beta/2.*psi(j,0)**2.*( z(1,j,k,0)**2. + z(2,j,k,0)**2. )

    enddo

    !-Renormalization 
    intEZ = intEZ - (alpha/2.*phi(j,0)**2. + beta/2.*psi(j,0)**2.)*meanphiSqINF(j)
    !!TESTING
    intPHiZ = intPHiZ - (alpha/2.*phi(j,0)**2.)*meanphiSqINF(j)
    intPSiZ = intPSiZ - (beta/2.*psi(j,0)**2.)*meanphiSqINF(j)

    !-Total energy density of Z along with interactions
    quantumEZ = (kEZ + gEZ + pEZ + intEZ)/dx**2      !<--Overall 1/dx^2 factor added here
    !!TESTING
    quanPHiZ=(kEZ + gEZ + pEZ + intPHiZ)/dx**2 
    quanPSiZ=(kEZ + gEZ + pEZ + intPSiZ)/dx**2 
    quanFree=(kEZ + gEZ + pEZ)/dx**2

    !-Zero-point energy
    kEZREN = 0.
    gEZREN = 0.
    pEZREN = 0.
        !---------PHI=ETA METHOD----------!
        !We calculate the energy density of quantum when phi=eta and psi=0 for vacuum; which is the zero-point energy.
        !This method is same as setting couplings to zero. This way it is easier to calculate. 
        !!This works only if the ends of the lattice stays in vacuum.
    do k=lx,rx
        !Kinetic energy density of  Z 
        kEZREN = kEZREN + (dzdt(1,rx,k,0)**2. + dzdt(2,rx,k,0)**2.)/2.
        !Gradient energy density of  Z 
        gEZREN = gEZREN + (   ( (z(1,rx,k,0)-z(1,rx-1,k,0))/dx )**2. &
                        + ( (z(2,rx,k,0)-z(2,rx-1,k,0))/dx )**2. )/2.          
        !Potential energy density of Z 
        pEZREN = pEZREN + ( mrho**2. * ( z(1,rx,k,0)**2. + z(2,rx,k,0)**2. ) )/2.         
    enddo
        !Subtract zero point energy
    quantumEZ = quantumEZ - (kEZREN+gEZREN+pEZREN)/dx**2
    !!TESTING
    quanPHiZ=quanPHiZ-(kEZREN+gEZREN+pEZREN)/dx**2
    quanPSiZ=quanPSiZ-(kEZREN+gEZREN+pEZREN)/dx**2
    quanFree=quanFree-(kEZREN+gEZREN+pEZREN)/dx**2
    write(1961,*)quanPHiZ
    write(1962,*)quanPSiZ
    write(1963,*)quantumEZ-(kEZ+gEZ+pEZ)
    write(1964,*)intEZ/dx**2
    write(1965,*)quanFree
    write(1966,*)intPHiZ/dx**2
    write(1967,*)intPSiZ/dx**2


    !-Total energy density
    sumE =  classicalEF + quantumEZ

    !-Total energy integral
    totalE = totalE + dx*sumE



    !!Turn on only when necessary!!
    !---PHI Energy
    kEphi = ((dphidt(j,0))**2.)/2
    gEphi = ((dphidx(j,0))**2.)/2
    pEphi = ( lambda*(phi(j,0)**2 - eta**2)**2 )/4

    EDphi = kephi + gEphi + pEphi !phi energy density
    totalEphi = totalEphi +  dx*(EDphi) !phi enegy
    totalPEphi = totalPEphi + dx*(pEphi)
    totalKEphi = totalKEphi + dx*(kEphi)
    totalGEphi = totalGEphi + dx*(gEphi)
     !Write phi energy density 
    write(1951,*)EDphi

    !---PSI Energy
    kEpsi = ((dpsidt(j,0))**2. )/2.
    gEpsi = ((dpsidx(j,0))**2. )/2.
    pEpsi = ((mpsi*psi(j,0))**2.)/2.

    EDpsi = kEpsi + pEpsi + gEpsi !psi energy density
    totalEpsi = totalEpsi + dx*(EDpsi)! + intEpsi)
    totalKEpsi = totalKEpsi + dx*(kEpsi)
    totalPEpsi = totalPEpsi + dx*(pEpsi)
    totalGEpsi = totalGEpsi + dx*(gEpsi)
     !Write psi energy density 
    write(1952,*)EDpsi


    ! !!Turn on only when necessary
    ! !Write Z energy density and total Z-energy
    write(1953,*)quantumEZ
    totalZE = totalZE + dx*quantumEZ

    

enddo
! print*,"TOTAL ENERGY: ",totalE


!! Turn on only when necessary
write(1901,*)totalEphi
write(1902,*)totalEpsi
write(1903,*)totalPEphi
write(1904,*)totalKEphi
write(1905,*)totalGEphi
write(1906,*)totalPEpsi
write(1907,*)totalKEpsi
write(1908,*)totalGEpsi
write(1909,*)totalZE
!Closing energy density recorders so there is no data unnecessary data accumulation)
! close(1951)
! close(1952)
! close(1953)

return 
end