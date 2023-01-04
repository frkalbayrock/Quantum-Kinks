subroutine find_zeros(f,counter,kink_flag) 

    !This subroutine finds the zeros of the given function 
    !and counts them only when we have a possible kink.

    include 'parameters.inc'
    integer j
    double precision , dimension(lx:rx,0:1) ::  f
    integer :: flag=0                   !Zero flag
    double precision :: xj,xj1
    double precision :: slope
    double precision :: zero
    integer nnr, nnl
    integer :: counter
    integer :: kink_flag

    !Set zero(root) counter to zero initially
    counter=0
   
    open(file='data/zeros.dat',unit=0)
    do j=lx,rx

        !--Check for kinks by looking if phi drops below -0.95*eta
        if(f(j,1).lt.-0.95*eta) then
            kink_flag=1         !possible kink formation
        endif
        
        !Check for zeros only when there is a possible kink otherwise not necessary.
        if(kink_flag==1) then

            call pbc(j,nnl,nnr)
            xj = dble(j)*dx
            xj1= dble(nnl)*dx
            
            !-Determine if there is change in sign or if there exits a zero-!
            if(f(j,1)==0) flag=1
            if (f(nnl,1) .lt. 0 .and. f(j,1) .gt. 0) flag=1
            if (f(nnl,1) .gt. 0 .and. f(j,1) .lt. 0) flag=1
            
            if(flag.eq.1) then
                counter=counter+1
            endif
            
            
            
            !-Linear interpolation to find the zero-!
            slope = (f(j,1)-f(nnl,1))/(xj-xj1)
            if(f(j,1)==0) then 
                write(0,*) 'j:',j
                zero= xj
                write(0,*) zero 
            else if (flag==1) then

                if (j==lx) then       !if the zero is between the end points
                    write(0,*) 'j**:',j 
                    zero = xj1 - f(nnl,1)/slope + L/2
                    write(0,*) zero   
                else 
                    write(0,*) 'j:',j
                    zero = xj1 - f(nnl,1)/slope
                    write(0,*) zero
                endif    

            endif
            flag=0

            if(counter==0) then
                kink_flag=0
            endif
            
        endif

    
    enddo
    
    ! print*,'Number of Zeros:',counter

    close(unit=0)
    
    return
    end