module zeroKinkModule
    implicit none

    contains

    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!
    subroutine find_zeros(f,zeroArray) 

        !This subroutine finds the zeros of the given function
        !and store the roots in an array.
        include 'parameters.inc'
        integer j
        double precision , dimension(lx:rx) ::  f
        integer :: flag=0                   !Zero flag
        double precision :: xj,xj1          !x-coordinate of jth lattice point and it's nnl
        double precision :: slope           
        double precision :: zero
        double precision, allocatable, dimension(:),intent(out) :: zeroArray    !Where we store the zeros
        integer nnr, nnl
        integer :: ierr
    
    
        !Set zero(root) counter to zero initially

        allocate(zeroArray(0),stat=ierr) !allocate the array with size 0 to be able to add zeros later.
            if(ierr /= 0) print*, "Allocation ERROR!","asdljasdkja"
        
        do j=lx,rx
    
            call pbc(j,nnl,nnr)
            xj = dble(j)*dx
            xj1= dble(nnl)*dx
            
        !--Determine if there is change in sign or if there exits a zero--!
            if (f(j)==0.d0) flag=1
            if (f(nnl) < 0.d0 .and. f(j) > 0.d0) flag=1
            if (f(nnl) > 0.d0 .and. f(j) < 0.d0) flag=1
            
        
        !--Linear interpolation to find the where zero  is exactly if it exits--!
            if(flag==1) then
    
                slope = (f(j)-f(nnl))/(xj-xj1)


                if(f(j)==0.d0) then
                    zero = xj
                else
                    if (j==lx) then       !--if the zero is between the end points
                        zero = xj1 - f(nnl)/slope + L/2  
                    else 
                        zero = xj1 - f(nnl)/slope
                    endif    
                endif
    
            !--Save the zeros into an array
                zeroArray=[zeroArray,zero]

            
            !--Recording to a file
                ! write(0,*) 'j:',j
                ! write(0,*) zero 
            endif
            
            
            flag=0
        enddo
    

    return
    end subroutine find_zeros
    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!


    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!
    subroutine zeroSmoother(zeroArray,zeroSmooth) 


        !Ignore the zeros too close too each other (passive smoothification)
        !This should get rid of the wrinkles on the kinks --> bounds states on top of kinks
        !and also field values only dipping to zero (that are also very close to each other)

        include 'parameters.inc'
        double precision, allocatable, dimension(:), intent(inout) :: zeroArray    
        double precision, allocatable, dimension(:), intent(out) :: zeroSmooth !Smoothed zeros
        double precision, allocatable, dimension(:) :: zeroArrayTemp          !Storage in between two checks
        double precision, allocatable, dimension(:) :: zeroTemp                !Temporary zeros storage (active storage)
        double precision, parameter :: kinkHalfWidht=sqrt(2.d0/lambda)*1/eta     !!can be put in parameters.inc
        double precision, parameter :: mltp = 4.0d0
        double precision, parameter :: widthCriterion=mltp*kinkHalfWidht
        integer :: ierr, j, i 
        double precision :: distance, xj, xjNext
        integer :: flag = 0     !When flag is up, it means there are at least two zeros that are too close to each other.


    
        allocate(zeroSmooth(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"
        
        !---Iron out the wrinkles---!
        do j=1,size(zeroArray)


            if (allocated(zeroTemp).eqv..FALSE.) then
                allocate(zeroTemp(0),stat=ierr)
                    if(ierr /= 0) print*, "Allocation ERROR!"
            endif

            !Runs until the last entry in the zero array
            !Last one will be considered seperately
            if (j /= size(zeroArray)) then
                
                !-Calculate the distance between current and the next zero      
                xj = zeroArray(j)
                xjNext = zeroArray(j+1) 
                distance = abs(xj-xjNext)
                
                !-Check if the distance is smaller than the kink width
                !If it is smaller it might be wrinkle(bound state) on kink
                !or just a dip of the field.
                    !Wrinkle would have odd number of consecutive zeros which we smooth out by averaging
                    !Dip would have even number of consecutive zeros which we delete from zeros.
                !Otherwise it is just a "smooth zero" which we save directly.
                if (distance < kinkHalfWidht) then
                    zeroTemp = [zeroTemp, zeroArray(j)]
                    flag=1
                    
                elseif(distance > kinkHalfWidht .and. flag==1) then
                    zeroTemp = [zeroTemp, zeroArray(j)]
                    flag=0      !lower the flag when the consecutive series is over
    
                    
                    if(mod(size(zeroTemp),2)==0) then !If it's a narrow dip, we don't record the zero at all.
                        !Do not smooth! 
                        !!We might change this -- right now we don't record these.
                        !!This might cause a problem, we'll see.
                        deallocate(zeroTemp,stat=ierr)
                            if(ierr /= 0) print*, "Deallocation ERROR!"
    
                    else    !In case of wrinkles;
                            !Take average of this series and add it to smoothified array
                        zeroSmooth = [zeroSmooth, Sum(zeroTemp)/size(zeroTemp)]
    
                        deallocate(zeroTemp,stat=ierr)
                            if(ierr /= 0) print*, "Deallocation ERROR!"
                    endif
    
    
                elseif (distance > kinkHalfWidht .and. flag==0) then 
                    zeroSmooth = [zeroSmooth, zeroArray(j)]      
            
    
                endif


            elseif (j == size(zeroArray) .and. flag==0) then
                zeroSmooth = [zeroSmooth, zeroArray(j)] 

            elseif (j == size(zeroArray) .and. flag==1) then
                zeroTemp = [zeroTemp, zeroArray(j)]
                flag=0
                if(mod(size(zeroTemp),2)==0) then !If it's a narrow dip, we don't record the zero at all.
                    !Do not smooth! 
                    !!We might change this -- right now we don't record these.
                    !!This might cause a problem, we'll see.
                    deallocate(zeroTemp,stat=ierr)
                        if(ierr /= 0) print*, "Deallocation ERROR!"

                else    !In case of wrinkles;
                        !Take average of this series and add it to smoothified array
                    zeroSmooth = [zeroSmooth, Sum(zeroTemp)/size(zeroTemp)]

                    deallocate(zeroTemp,stat=ierr)
                        if(ierr /= 0) print*, "Deallocation ERROR!"

                endif                    
            endif

        enddo


        !Just to be sure 
        if (allocated(zeroTemp).eqv..TRUE.) then
            deallocate(zeroTemp,stat=ierr)
            if(ierr /= 0) print*, "Deallocation ERROR!"
        endif


        !---Clean zeros that causes peaks----! 
        !This part attempts to clean the peaks between the kink-antikink 
        !pairs to avoid misidentifying partners.
        !Let's say we have an anti-kink and we wanna find its pair kink. 
        !If there is a peak near the kink before the kink itself,
        !then the identifier would think that as a kink, because it's
        !well seperated from the anti-kink and might be moving in a way that
        !the distance between t0 and t1 increases. 
        !((Worse: if it's moving faster in the direction of anti-kink then 
        !distance will be lowered and the anti-kink as well will be ignored.))
        !-Goal is to use same idea as ironing the wrinkles with different 
        !-distance criteria and clean the peaks in between pairs.

        !clean the array and copy its content into the temporary one
        zeroArrayTemp=zeroSmooth
        deallocate(zeroSmooth,stat=ierr)
                if(ierr /= 0) print*, "Deallocation ERROR!"
        allocate(zeroSmooth(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"
        
        !treat zeroArrayTemp as zeroArray from now on
        do j=1,size(zeroArrayTemp)

            if (allocated(zeroTemp).eqv..FALSE.) then
                allocate(zeroTemp(0),stat=ierr)
                    if(ierr /= 0) print*, "Allocation ERROR!"
            endif


            !Runs until the last entry in the zero array
            !Last one will be considered seperately
            if (j /= size(zeroArrayTemp)) then

                !-Calculate the distance between current and the next zero      
                xj = zeroArrayTemp(j)
                xjNext = zeroArrayTemp(j+1) 
                distance = abs(xj-xjNext)

                if (distance < widthCriterion) then
                    zeroTemp = [zeroTemp, zeroArrayTemp(j)]
                    flag=1
                    
                elseif(distance > widthCriterion .and. flag==1) then
                    zeroTemp = [zeroTemp, zeroArrayTemp(j)]
                    flag=0      !lower the flag when the consecutive series is over
                    
                    if(mod(size(zeroTemp),2)==0) then !If it's a narrow dip, we don't record the zero at all.
                        !Do not smooth! 
                        ! print*,zeroTemp
                        deallocate(zeroTemp,stat=ierr)
                            if(ierr /= 0) print*, "Deallocation ERROR!"
                    else 
                        !!DO SOME STUFF!!
                        !! I don't have a method yet to distinguish kinks inside the close series;
                        !! If we have a dip inside kink we are good 
                        !! but if it's right outside of the pair then don't know which one to pick correctly.
                        print*,"There is a dip close to a possible kink"
                        !--In case we have a dip in between kink pairs.
                        !Need the topological charge to determine whether we are picking far left or far right.
                        !Notice the zeros that in the zeros array, the odd number ones are
                        !with negative slope and even ones have positive slope.
                        !Thus, a series starts with odd number, topological charge of the series must be negative and so on.
                        if (mod(j,2)==0) then
                            zeroSmooth=[zeroSmooth, zeroTemp(size(zeroTemp))]
                        else
                            zeroSmooth=[zeroSmooth, zeroTemp(1)]
                        endif
                        
                        deallocate(zeroTemp,stat=ierr)
                            if(ierr /= 0) print*, "Deallocation ERROR!"
                    endif

                elseif (distance > widthCriterion .and. flag==0) then 
                    zeroSmooth = [zeroSmooth, zeroArrayTemp(j)]      

                endif

            elseif (j == size(zeroArrayTemp) .and. flag==0) then
                zeroSmooth = [zeroSmooth, zeroArrayTemp(j)] 

            elseif (j == size(zeroArrayTemp) .and. flag==1) then
                zeroTemp = [zeroTemp, zeroArrayTemp(j)]
                flag=0
                if(mod(size(zeroTemp),2)==0) then !If it's a narrow dip, we don't record the zero at all.
                    !Do not smooth! 
                    deallocate(zeroTemp,stat=ierr)
                        if(ierr /= 0) print*, "Deallocation ERROR!"
                else 
                    !!DO SOME STUFF!!
                    !! I don't have a method yet to distinguish kinks inside the close series
                    !! If we have a dip inside kink we are good 
                    !! but if it's right outside of the pair then don't know which one to pick correctly.
                    print*,"There is a dip close to a possible kink-2"

                    !Don't need "if" statement since j is even already here for sure.
                    zeroSmooth=[zeroSmooth,zeroTemp(size(zeroTemp))]

                    deallocate(zeroTemp,stat=ierr)
                        if(ierr /= 0) print*, "Deallocation ERROR!"
                endif
            endif

        enddo

    return
    end subroutine
    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!

    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!
    subroutine zerosMatch(zeroOG,zeroSmooth,zeroFinal) 
        !This will match the zeros of the smooth function
        !which are more likely to be kinks to the zeros in the original data.
        !We have to do this because smoothing will affect the positions 
        !and velocities of the original data.
        include 'parameters.inc'
        double precision, allocatable, dimension(:), intent(inout) :: zeroOG
        double precision, allocatable, dimension(:), intent(inout) :: zeroSmooth
        double precision, allocatable, dimension(:), intent(out) :: zeroFinal
        double precision, allocatable, dimension(:) :: zeroSmoothFixed  !where we removed the zeros that don't have partner.
        double precision :: currentZero
        integer :: j,i,ierr, flag, count
        double precision, parameter :: kinkHalfWidht=sqrt(2.d0/lambda)*1/eta     !!can be put in parameters.inc
        double precision ,parameter :: distanceCriteria = 3.0d0          !How much of a difference is allowed 
                                                                         !between zeros symmetric around 0 (in smoothzeros)

        allocate(zeroFinal(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"
        allocate(zeroSmoothFixed(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"


        !----Symmetrize the zeroSmooth array----! 
            !First check zeros of the smoothed to match on both sides of 0.
            !If they don't match then delete the one that is in the array.
            !We rebuild the smoothed zeros array with zeros that have a partner.
        ! print*,"Smooth zeros",zeroSmooth
        do i=1,size(zeroSmooth)
            currentZero=zeroSmooth(i)   !Zero to be checked
            do j=1,size(zeroSmooth)
                if (i/=j) then
                    if (abs(abs(currentZero)-abs(zeroSmooth(j)))<distanceCriteria) then
                        !then it means this guy has a partner on the other side
                        !which we keep;
                        zeroSmoothFixed=[zeroSmoothFixed,currentZero]
                    endif
                endif
            enddo
        enddo
        print*,"Fixed",zeroSmoothFixed
        print*,"OG",zeroOG

        !----Match the smoothed zeros to the original ones----!
            !so we get the zeros in the original data
            !that are more likely to be kinks
        do i=1,size(zeroSmoothFixed)
            do j=1,size(zeroOG)
                if (abs(zeroSmoothFixed(i)-zeroOG(j)) < 2.d0*kinkHalfWidht ) then
                    zeroFinal = [zeroFinal, zeroOG(j)]
                endif
            enddo
        enddo

        ! print*,"Differences:",zeroOG-zeroSmoothFixed
        

        !----Find the zeros we missed----!
            !We can use the symmetry around 0 to recover some zeros we missed.
            !This happens as a result of smoothing; 
            !Smoothed functions not necessarily symmetric around 0.
        do i=1,size(zeroFinal) !!Since we only go over this line once it is fine to have a changing size later.
            currentZero=zeroFinal(i)
            flag=1  !Flag is up; assume no partner, if there is one lower the flag
            do j=1,size(zeroFinal)
                if (i/=j) then
                    if (abs(abs(currentZero)-abs(zeroFinal(j))) < 0.5d0) then
                        flag=0
                    endif
                endif
            enddo
            !If flag is not lowered after checking everything than it means no partner
            if (flag==1) then
                zeroFinal=[zeroFinal,-zeroFinal(i)]
            endif
        enddo
        print*,"Final",zeroFinal

        !---Make sure what we just added is not an imaginary data point---!
            !We encountered problems due to numerical error 
            !--> field is not exactly symetric on both sides of zero
            !Adding missed zero procedure was adding imaginary stuff because 
            !it couldn't find a match on the other side that is close as 10^-3 -> already increased that for better results
            !But just in case we wanna check if we added something that's not even real data.
            !So we check for duplicates
            !!For now all I do is to give an error message, should be enough.
        do i=1,size(zeroFinal)
            count=0
            currentZero=zeroFinal(i)
            do j=1,size(zeroFinal)
                if (abs(currentZero-zeroFinal(j)) < 1.0d0) then
                    count=count+1
                endif
            enddo
            if (count>1) then
                print*,"---Duplicate data---"
                print*,"Stopping the run"
                stop
            endif
        enddo


        !Reorder in case the array is not from lower to higher values
        !and store it in the final array
        call quicksort(zeroFinal)


    return
    end subroutine zerosMatch

    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!
    subroutine zeros_check(zero0,zero1) 

        !Check if the zeros from t0 to t1 changes
        !If changes we need to clear the data (not done yet)
        !!At this stage we just mention the problem and need to stop the rest of the run. 
        include 'parameters.inc'

        double precision , allocatable , dimension(:), intent(inout) :: zero0 !zeros of previous time step
        double precision , allocatable , dimension(:), intent(inout) :: zero1 !zeros of last time step
        double precision , allocatable , dimension(:) :: zeroTemp
        double precision , parameter :: distance=1.0d0  !to check t0t1 zeros closeness !!might change it 
                                                       !!need changing anyway since we will look at further time apart t0-t1
        integer :: j,i,ierr
        double precision , parameter :: interval=5 !!move it to parameters.inc
        integer :: count!!

        
        !First check if we have the same number zeros
        if (size(zero0)/=size(zero1)) then
            print*,'Number of zeros dont match!'
            print*,"t0:", size(zero0)
            print*,"t1:", size(zero1)
            print*,"Attempting a fix..."


            !-Find which one has smaller elements.
            if (size(zero0)<size(zero1)) then
                !-Save zero1 into a temp array
                zeroTemp=zero1
                deallocate(zero1,stat=ierr)
                    if(ierr /= 0) print*, "Deallocation ERROR!"
                allocate(zero1(0),stat=ierr)
                    if(ierr /= 0) print*, "Allocation ERROR!"
                !-Reconstruct zero1 by comparing to zero0
                do j=1,size(zero0)
                    count=0!!
                    do i=1,size(zeroTemp)
                        if (abs(zeroTemp(i)-zero0(j))<distance) then
                            count=count+1!!
                            zero1 = [zero1,zeroTemp(i)]
                            !exit !!A failsafe to make sure we only add 1 element for each j
                                  !!I could do this but it won't solve it, it might mismatch the zeros
                                  !!which would give wrong velocities.
                                  !!We need data so that it would be solved before it comes here.
                        endif
                    enddo
                    if (count>1) then               !!For now we only give a warning message. 
                        print*,"Attempt failed!"    !!(if we test it and get this message we gotta change stuff from earlier)
                        print*,"Error occured when comparing t0vst1 zeros"
                        print*,"STOPPING THE PROGRAM"
                        stop
                    endif
                enddo
            elseif (size(zero0)>size(zero1)) then
                !-Save zero0 into a temp array
                zeroTemp=zero0
                deallocate(zero0,stat=ierr)
                    if(ierr /= 0) print*, "Deallocation ERROR!"
                allocate(zero0(0),stat=ierr)
                    if(ierr /= 0) print*, "Allocation ERROR!"
                !-Reconstruct zero0 by comparing to zero1
                do j=1,size(zero1)
                    count=0!!
                    do i=1,size(zeroTemp)
                        if (abs(zeroTemp(i)-zero1(j))<distance) then
                            count=count+1!!
                            zero0 = [zero0,zeroTemp(i)]
                            ! exit
                        endif
                    enddo
                    if (count>1) then               !!For now we only give a warning message. 
                        print*,"Attempt failed!"    !!(if we test it and get this message we gotta change stuff from earlier)
                        print*,"Error occured when comparing t0vst1 zeros"
                        print*,"STOPPING THE PROGRAM"
                        stop
                    endif
                enddo
            endif
            
            deallocate(zeroTemp,stat=ierr)
                if(ierr /= 0) print*, "Deallocation ERROR!"

        else

            !Then make sure their positions are close to each other at t0 ve t1;
            !If so, they must be the same zeros
            !If not then they may be different and they need to be treated before checking for kinks
            do j=1,size(zero0)
                if(zero0(j)>zero1(j)+interval .or. zero0(j)<zero1(j)-interval ) then
                    print*,'Zeros dont match!'
                    !!DO SOMETHING!! later...
                    exit
                endif
            enddo

        endif

        !At this stage we should have the clean zeros data.
        !Assume now that all the zeros match betweeen two time frames:
        !in terms of number and the location (they are relatively close, element by element; j to j)
        
    return
    end subroutine zeros_check
    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!


    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!
    subroutine kinkIdentifier(zero0,zero1,kinks,kinks0)
        
        !Our goal is to determine whether the given zeros are kinks or not.
        !For that purpose we check the two zeros consecutively for 
        ! 1) POSITIONS => they should NOT be close since we check at the very end of simulation
        ! 2) DISTANCE (kink-antikink) => they should be moving in opposite directions
        !!(This might ignore kinks created at the very end but we don't expect them anyway)
        

        include 'parameters.inc'
 
        double precision, allocatable, dimension(:) :: zero0  !zeros of previous time step    
        double precision, allocatable, dimension(:) :: zero1  !zeros of last time step
        double precision, allocatable, dimension(:,:) :: zeros !put both in a single array for easy coding
        double precision, allocatable, dimension(:) :: kinks0
        double precision, allocatable, dimension(:) :: kinks  !Store the found kinks
        integer :: kinkFlag1=0                                !Two kink flags - 1 checks closeness 
        integer :: kinkFlag2=0                                !other checks if the distance increased between zeros   
        double precision, dimension(0:1) :: distance          !(0) represents previous time step, (1) last
        double precision, dimension(0:1) :: xj,xjNext           
        integer :: j,i,t
        double precision :: kinkWidht=2*sqrt(2.d0/lambda)*1/eta     !!can be put in parameters.inc
        integer :: mltp=4         !Multiplier for widht of the kink !!can be put in parameters.inc
        integer :: ierr           !Allocation error check
        

        allocate(kinks(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"
        allocate(kinks0(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"
        allocate(zeros(size(zero0),0:1),stat=ierr) !0:1 is the time coordinate
            if(ierr /= 0) print*, "Allocation ERROR!"
        zeros(:,0)=zero0
        zeros(:,1)=zero1



        do j=1,size(zero0),2
            
            !Get the two consecutive zeros for each time
            do t=0,1
                xj(t) = zeros(j,t)
                xjNext(t) = zeros(j+1,t)
                distance(t) = abs(xj(t)-xjNext(t))
            enddo

            !--First, check if this one and next close to each other at the last time step (t=1)
            if (distance(1)>mltp*kinkWidht) then
                kinkFlag1 = 1
            endif

            !--Second, check if they moved apart
            if( (distance(1) - distance(0)) > 0 ) then
                kinkFlag2 = 1
            endif

            !!For testing purposes
            ! if (j==3) then
            !     print*,"which zero?: ",zeros(j,0)
            !     print*,"next one?: ",zeros(j+1,0)
            !     print*,"flags:"
            !     print*,kinkFlag1
            !     print*,kinkFlag2
            ! endif
            !!

            !If both flags are up then add these (kink+anti-kink) to kink array
            if (kinkFlag1==1 .and. kinkFlag2==1) then
                kinks0=[kinks0 , zero0(j),zero0(j+1)]
                kinks=[kinks, zero1(j), zero1(j+1)]
            endif
            
            !Reset flags for next zero
            kinkFlag1=0
            kinkFlag2=0
        enddo


    end subroutine kinkIdentifier
    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!


    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!
    recursive subroutine quicksort(array)

        double precision, intent(inout)::array(:)
        double precision :: temp,pivot
        integer :: i,j,last,left,right

        last=size(array)

        if (last.lt.50) then ! use insertion sort on small arrays
        do i=2,last
            temp=array(i)
            do j=i-1,1,-1
                if (array(j).le.temp) exit
                array(j+1)=array(j)
            enddo
            array(j+1)=temp
        enddo
        return
        endif
        ! find median of three pivot
        ! and place sentinels at first and last elements
        temp=array(last/2)
        array(last/2)=array(2)
        if (temp.gt.array(last)) then
        array(2)=array(last)
        array(last)=temp
        else
        array(2)=temp
        endif
        if (array(1).gt.array(last)) then
        temp=array(1)
        array(1)=array(last)
        array(last)=temp
        endif
        if (array(1).gt.array(2)) then
        temp=array(1)
        array(1)=array(2)
        array(2)=temp
        endif
        pivot=array(2)

        left=3
        right=last-1
        do
        do while(array(left).lt.pivot)
            left=left+1
        enddo
        do while(array(right).gt.pivot)
            right=right-1
        enddo
        if (left.ge.right) exit
        temp=array(left)
        array(left)=array(right)
        array(right)=temp
        left=left+1
        right=right-1
        enddo
        if (left.eq.right) left=left+1
        call quicksort(array(1:left-1))
        call quicksort(array(left:))

    end subroutine quicksort
    !------------------------------------------------------------------------------------------------!
    !------------------------------------------------------------------------------------------------!

end module
