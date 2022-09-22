        subroutine diasym(a,eig,n)
        implicit none

        integer :: n,l,inf
        double precision :: a(n,n), eig(n),work(n*(3+n/2)) 
        
        l = n*(3+n/2)

        call dsyev('V','U',n,a,n,eig,work,l,inf)

        end subroutine diasym 
