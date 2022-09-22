subroutine omegaIC(phi,psi,S_omgZero,invS_omgZero)

!This subroutine 

implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, psi         !Fields 
double precision , dimension(lx:rx,lx:rx) :: omega          !omega^2 matrix
double precision , dimension(lx:rx,lx:rx) :: x, S_omgZero, invS_omgZero !S:sqrt --> sqrt(omega_zero) and inverse[sqrt(omega_zero)]
double precision , dimension(lx:rx,lx:rx) :: diag_S_omgZero, diag_invS_omgZero !Diagonalized above matrices
double precision , dimension(lx:rx) :: eig
double precision , dimension(N) :: eigTemp
integer :: j,k


     do j=lx,rx
          do k=lx,rx
               if(j.eq.k) then
                    omega(j,k)=(2./dx**2) - mphi**2 &
                              + 3.*lambda*phi(j,0)**2 + alpha*psi(j,0)**2
               else if (j.eq.(k+1)) then
                    omega(j,k) = -1./dx**2.
               else if (j.eq.(k-1)) then
                    omega(j,k) = -1./dx**2.
               else if (j.eq.lx.AND.k.eq.rx) then    !! These are due to pbc
                    omega(j,k) = -1./dx**2.          !!
               else if (j.eq.rx.AND.k.eq.lx) then    !!
                    omega(j,k) = -1./dx**2.          !!
               else
                    omega(j,k)=0.
               endif
          enddo
     enddo
     
     x(:,:) = omega(:,:)
     
     call diasym(x,eigTemp,N)
     eig(:) = eigTemp(:)  

     do j=lx,rx
          do k=lx,rx
               if(j.eq.k) then
                    diag_S_omgZero(j,k)=eig(j)**(0.250d0)
                    diag_invS_omgZero(j,k)=eig(j)**(-0.25d0)
               else
                    diag_S_omgZero(j,k)=0.0d0
                    diag_invS_omgZero(j,k)=0.0d0
               endif
          enddo
     enddo

     
     !       y=matmul(transpose(x),omega)
     !       p=matmul(y,x)
     S_omgZero    = matmul(matmul(x,diag_S_omgZero),transpose(x))
     invS_omgZero = matmul(matmul(x,diag_invS_omgZero),transpose(x))

return 
end