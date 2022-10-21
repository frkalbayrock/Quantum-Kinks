subroutine initialConditions(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF)

!This subroutine sets the initial conditions for fields to be time evolved. 
!The field arrays: f(k,m); k:discrete space coordinate  //  m: time coordinate--0:present 1:new time step
!CQC matrices: z(a,b,c,d); a:re,im  //  b,c:matrix entries  //  d: time coordinate--0:present 1:new time step
implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt , psi, dpsidt  !Fields and their time derivatives
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt            !CQC Matrices 
double precision , dimension(lx:rx,lx:rx) :: S_omgZero, invS_omgZero  !S:sqrt --> sqrt(omega_zero) and inverse[sqrt(omega_zero)]
double precision , dimension(lx:rx)     ::  meanphiSqINF                                     !<phi_q^2> at t=0 and alpha=0 used for renormalization  
integer :: j, k
double precision :: x

!----Parameters for the field psi (Gaussian pluck)---!
double precision, parameter :: g_amp = 1.0
double precision, parameter :: x0 = 20
double precision, parameter :: g_k=0.1
double precision, parameter :: g_v=-0.6
double precision, parameter :: g_gamma = 1/sqrt(1-g_v**2)
!-----------------------------------------------------!


    do j=lx,rx
        
        x = dble(j)*dx
        !~~initial condition for PHI~~!
        phi(j,0)    = eta !+ 0.15d0!- 0.42264d0
        dphidt(j,0) = 0.0     !!not sure about this


        !~~initial condition for PSI~~!
        !___________Gaussian Pluck__________!
        psi(j,0)    = g_amp* ( exp(-g_k*(g_gamma*(x-x0))**2) + exp(-g_k*(g_gamma*(x+x0))**2) )
        dpsidt(j,0) = 2*g_amp* g_k* g_v* g_gamma**2* ( (x-x0)* exp(-g_k*(g_gamma*(x-x0))**2)  &
                    - (x+x0)* exp(-g_k*(g_gamma*(x+x0))**2))
        !___________________________________!
        
        write(20,*) phi(j,0)
        write(21,*) psi(j,0)
    enddo
    
    ! ! !~~initial conditions for z~~!
    call omegaIC(phi,psi,S_omgZero,invS_omgZero)  
    do j=lx,rx
        do k=lx,rx
    
          z(1,j,k,0)    = 0.
          dzdt(2,j,k,0) = 0.

          z(2,j,k,0)    = -sqrt(dx/2.)*invS_omgZero(j,k)
          dzdt(1,j,k,0) = sqrt(dx/2.)*S_omgZero(j,k)

        enddo
    enddo


    ! meanphiSqINF = 0.
    ! do k=lx,rx
    !     meanphiSqINF = meanphiSqINF + (z(1,rx,k,0)**2 + z(2,rx,k,0)**2)
    ! enddo

    
    do j=lx,rx
        meanphiSqINF(j) = 0.
        do k=lx,rx
            meanphiSqINF(j) = meanphiSqINF(j) + (z(1,rx,k,0)**2 + z(2,rx,k,0)**2)
        enddo
        write(250,*)meanphiSqINF(j)
    enddo


    !!TESTING
    call omegaREN(phi,psi,S_omgREN,invS_omgREN)  
    do j=lx,rx
        do k=lx,rx
    
          zREN(1,j,k,0)    = 0.
          dzdtREN(2,j,k,0) = 0.

          zREN(2,j,k,0)    = -sqrt(dx/2.)*invS_omgREN(j,k)
          dzdtREN(1,j,k,0) = sqrt(dx/2.)*S_omgREN(j,k)

        enddo
        ! write(250,*)meanphiSqINF(j)
    enddo

    do j=lx,rx
        meanphiSqINFREN(j) = 0.
        do k=lx,rx
            meanphiSqINFREN(j) = meanphiSqINFREN(j) + (zREN(1,j,k,0)**2 + zREN(2,j,k,0)**2)
        enddo
        write(251,*)meanphiSqINFREN(j)
    enddo
    !!


    



    ! !!TESTING - Considering lambda=0 case separately so we can do renorm correctly and compare with the current way.
    ! call omegaREN(phi,psi,S_omgREN,invS_omgREN)  
    ! do j=lx,rx
    !     do k=lx,rx
    
    !       zREN(1,j,k,0)    = 0.
    !       dzdtREN(2,j,k,0) = 0.

    !       zREN(2,j,k,0)    = -sqrt(dx/2.)*invS_omgREN(j,k)
    !       dzdtREN(1,j,k,0) = sqrt(dx/2.)*S_omgREN(j,k)

    !     enddo
    ! enddo

    ! do j=lx,rx
    !     meanphiSqINFREN(j) = 0.
    !     do k=lx,rx
    !         meanphiSqINFREN(j) = meanphiSqINFREN(j) + (zREN(1,j,k,0)**2 + zREN(2,j,k,0)**2)
    !     enddo
    !     write(251,*)meanphiSqINFREN(j)
    ! enddo
    ! !!


    



    
return 

end