subroutine find_zeros(f,counter,kink_flag) 
    !This subroutine finds the zeros of a given field (function) at at certain time step.
    !It also raises a flag if there a zero to indicate there is a possible kink
    
        implicit none
        include 'parameters.inc'
        integer j
        double precision , dimension(lx:rx,0:1) ::  f
        integer :: flag=0
        double precision :: xj,xj1
        double precision :: slope
        double precision :: zero
        integer nnr, nnl
        integer :: counter
        integer :: kink_flag
        
        !Set zero(root) counter to zero initially
        counter=0
    
        open(file='data/zeros.dat',unit=0) !!might wanna change this -- take it outside
        do j=lx,rx
    
            call pbc(j,nnl,nnr)
            xj = dble(j)*dx
            xj1= dble(nnl)*dx
            
            !-Determine if there is change in sign or if there exits a zero-!
            if(f(j,1).eq.0) flag=1
            if (f(nnl,1) .lt. 0 .and. f(j,1) .gt. 0) flag=1
            if (f(nnl,1) .gt. 0 .and. f(j,1) .lt. 0) flag=1
            
            if(flag.eq.1) then
                counter=counter+1
            endif
            
            
            
            !-Linear interpolation to find the zero-!
            slope = (f(j,1)-f(nnl,1))/(xj-xj1)
            if(f(j,1).eq.0) then 
                write(0,*) 'j:',j
                zero= xj
                write(0,*) zero 
            else if (flag .eq. 1) then
    
                if (j.eq.lx) then       !if the zero is between the end points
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
        enddo
        ! print*,'Number of Zeros:',counter
        if(counter.gt.0) then
            kink_flag=1    
        endif
    
        close(unit=0)
        
        return
        end