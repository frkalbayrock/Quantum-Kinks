subroutine kinkSpotter2(f,kink_flag2) 

    !This subroutine tries to spot the kinks by checking the field dips below -0.95*eta. 
    !When field dips below this value at position x_j(trigger),kink_flag is raised.
    !Then it is lowered if the field values at every x goes above -0.8*eta

    include 'parameters.inc'
    integer j
    double precision , dimension(lx:rx,0:1) ::  f
    integer :: flag=0                   !Zero flag
    double precision :: xj,xj1
    double precision :: slope
    double precision :: zero
    integer nnr, nnl
    integer :: counter
    integer :: kink_flag2

    !Set zero(root) counter to zero initially
    counter=0
   

    do j=lx,rx

        !--Check for kinks by looking if phi drops below -0.95*eta
        if(f(j,1).lt.-0.95*eta .and. kink_flag2/=1) then
            kink_flag2=1         !possible kink formation
            ! print*,"KINKFLAG-2 is up now"
            counter=1
            exit
        endif
        
        
        if(f(j,1)<-0.8 .and. kink_flag2==1) then
            counter=1
            exit
        endif

    enddo
    
    if(counter==0 .and. kink_flag2==1) then
        kink_flag2=0
        ! print*,"KINKFLAG-2 is down now"
    endif

    ! print*,kink_flag2
    
    return
    end