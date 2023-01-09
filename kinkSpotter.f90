subroutine kinkSpotter(f,kink_flag,kink_flag2,xjTrigger,fMin,threshold,t) 

    !This subroutine tries to spot the kinks by checking the field dips below -0.95*eta. 
    !When field dips below this value at position x_j(trigger),kink_flag is raised.
    !Then it follows the trigger position for a minimum value.
    !Once the previous step confirmed as minimum, we set a threshold using this minima of the field.
    !The threshold is solely based on the potential energy of single particle on the double well.
    !Find the minima of the field, plug it into the potential 
    !and use it to solve for other field values to give the same potential.
    !Once all the field values goes above the threshold kink_flag is lowered and everything reset.

    include 'parameters.inc'
    integer j
    double precision , dimension(lx:rx,0:1) ::  f
    integer :: counter
    integer :: kink_flag, kink_flag2
    double precision :: threshold,xjTrigger,fMin
    integer, intent(in) :: t

   counter = 0
   counter2=0

    do j=lx,rx

        
        !--Check for kinks by looking if phi drops below -0.95*eta
        if(f(j,1) .lt. -0.95*eta .and. kink_flag==0 ) then
            kink_flag=1            !possible kink formation
            xjTrigger = j          !save position that raised the flag and start tracking
            fMin=f(xjTrigger,1)    !local minima at the position triggered kink_flag
            counter=1              !we have at least one below "threshold"
            exit                   !once flag raised no need to check the rest
        endif

        if(f(j,1) < threshold .and. kink_flag==1) then
            counter=1              !we have at least one below "threshold"
        endif


    enddo

    
    !--If there is nothing left below threshold then time to lower the flag and reset.
    if (counter==0 .and. kink_flag==1) then
        kink_flag=0
        xjTrigger = xjTrigger_initial
        fMin = fMin_initial
        threshold = threshold_initial
    endif

    !--Updating the threshold after we hit the minima of the field with the trigger x_j.
    if (f(xjTrigger,1) > fMin .and. kink_flag==1) then
        threshold=-sqrt(-fMin**2 + 2*eta**2)
    elseif (f(xjTrigger,1) < fMin .and. kink_flag==1) then
        fMin=f(xjTrigger,1)
    endif


    return
    end