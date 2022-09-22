subroutine fieldFlux(j,t,phi,phiFlux,psi,psiFlux,z,zflux,meanphiSqINF)

!This subroutine calculates common part in the e.o.m. for the dfdt integration.
!Differential equations that are being solved involves second time derivatives.
!We use the field and it's time derivative (dfdt) to write down the e.o.m.'s 
!So the diff. equations are just first order. i.e. d(dfdt)dt = ...
!We first time integrate this and find dfdt and then we integrate dfdt to find f.
!The integration of dfdt: dfdt(1)= dfdt(0)+dt*(R(0)) -- 0,1 time coordinates
!This subroutine gives the function R(0) for each field.

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, psi         !Fields 
double precision , dimension(lx:rx)     :: phiFlux, psiFlux
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z
double precision , dimension(2,lx:rx,lx:rx) :: zflux
double precision , dimension(lx:rx) :: meanphiSqINF
double precision :: meanphiSq
integer :: j,nnl,nnr,t,k



    !~~~~~ Periodic B.C.'s
    call pbc(j,nnl,nnr)
    !~~~~~

    meanphiSq=0.0
    do k=lx,rx
        meanphiSq = meanphiSq + z(1,j,k,t)**2 + z(2,j,k,t)**2      
    enddo

    psiFlux(j) = ( ( psi(nnr,t) - 2.*psi(j,t) + psi(nnl,t) )/dx**2 &
                - ( mpsi**2 + alpha/dx**2*(meanphiSq - meanphiSqINF(j)) &
                + alpha*phi(j,t)**2 )*psi(j,t) )                     
    
    phiFlux(j)= ( ( phi(nnr,t) - 2.*phi(j,t) + phi(nnl,t) )/dx**2  &
                + ( mphi**2 - 3.*lambda/dx**2*(meanphiSq - meanphiSqINF(j)) &
                - alpha*psi(j,t)**2 )*phi(j,t) &
                - lambda*(phi(j,t)**3) )
    ! !!TESTING!!
    ! phiFlux(j)= 0


    do k=lx,rx
        zflux(1,j,k) = ( ( z(1,nnr,k,t) - 2.*z(1,j,k,t) + z(1,nnl,k,t) )/dx**2 &
                       + ( mphi**2 - 3.*lambda*phi(j,t)**2 - alpha*psi(j,t)**2 ) * z(1,j,k,t) )
        zflux(2,j,k) = ( ( z(2,nnr,k,t) - 2.*z(2,j,k,t) + z(2,nnl,k,t) )/dx**2 &
                       + ( mphi**2 - 3.*lambda*phi(j,t)**2 - alpha*psi(j,t)**2 ) * z(2,j,k,t) )

        ! !!TESTING!!
        ! zflux(1,j,k) = ( ( z(1,nnr,k,t) - 2.*z(1,j,k,t) + z(1,nnl,k,t) )/dx**2 &
        !     + ( mphi**2 - 3.*lambda*eta**2 - alpha*psi(j,t)**2 ) * z(1,j,k,t) )
        ! zflux(2,j,k) = ( ( z(2,nnr,k,t) - 2.*z(2,j,k,t) + z(2,nnl,k,t) )/dx**2 &
        !     + ( mphi**2 - 3.*lambda*eta**2 - alpha*psi(j,t)**2 ) * z(2,j,k,t) )

        ! !!TESTING!!               
    enddo

    
return 
end