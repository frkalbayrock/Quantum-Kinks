subroutine find_zeros(f,counter) 

    !This subroutine finds the zeros of the given function
    !and store the roots in an array.

    include 'parameters.inc'
    integer j
    double precision , dimension(lx:rx,0:1) ::  f
    integer :: flag=0                   !Zero flag
    double precision :: xj,xj1
    double precision :: slope
    double precision :: zero
    double precision, allocatable, dimension(:) :: zerosArray
    integer nnr, nnl
    integer :: counter,loopCounterZero

    ! open(file='data/zeros.dat',unit=0)

    !Set zero(root) counter to zero initially
    counter=0
    allocate(zerosArray(0))
    
    do j=lx,rx

        call pbc(j,nnl,nnr)
        xj = dble(j)*dx
        xj1= dble(nnl)*dx
        
    !--Determine if there is change in sign or if there exits a zero--!
        if(f(j,1)==0.d0) flag=1
        if (f(nnl,1) < 0.d0 .and. f(j,1) > 0.d0) flag=1
        if (f(nnl,1) > 0.d0 .and. f(j,1) < 0.d0) flag=1
        
    
    !--Linear interpolation to find the where zero  is exactly if it exits--!
        if(flag==1) then

            counter=counter+1       !--zero counter
            slope = (f(j,1)-f(nnl,1))/(xj-xj1)

            if(f(j,1)==0.d0) then
                zero = xj
            else
                if (j==lx) then       !--if the zero is between the end points
                    zero = xj1 - f(nnl,1)/slope + L/2  
                else 
                    zero = xj1 - f(nnl,1)/slope
                endif    
            endif

        !--Save the zeros into an array
            zerosArray=[zerosArray,zero]
        
        !--Recording to a file
            ! write(0,*) 'j:',j
            ! write(0,*) zero 
        endif
        
        
        flag=0
    enddo

    

    close(unit=0)
    
return
end

