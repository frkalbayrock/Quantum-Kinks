subroutine findKinks(phi,errorFlag)
    
    !This subroutine 

    use zeroKinkModule
    implicit none
    include 'parameters.inc'
    integer :: timeInterval
    integer, intent(out) :: errorFlag       !1: error for zerosMatch , 2:error for zerosCheck
    !Main variables
    double precision, dimension(lx:rx,0:1) :: phi
    integer j,i,time
    !Zeros and smoothing
    double precision, dimension(lx:rx) :: xTemp
    double precision , allocatable , dimension(:) :: zeroArray
    double precision , allocatable , dimension(:) :: zeroArraySmooth
    double precision , allocatable , dimension(:) :: zeroArrayPerm
    double precision , allocatable , dimension(:) :: zeroArrayPermSmooth
    double precision , allocatable , dimension(:) :: zeroFinal
    double precision , allocatable , dimension(:) :: zerost0
    double precision , allocatable , dimension(:) :: zerost1
    double precision, allocatable, dimension(:) :: kinks  !Store the found kinks
    double precision, allocatable, dimension(:) :: kinks0
    double precision, allocatable, dimension(:) :: kinksVel
    integer :: ierr
    !For spline
    integer :: iopt=0,k=3,m=N+2,nest=1008, ipar=1, idim=1
    integer ,parameter ::  lwrk=28000, nc=1008
    integer ::  mx=N+2
    integer ::  ier=0,nn=0
    ! double precision ,dimension(nc) :: c !!MAYBE CHANGE THESE TOO TO REAL
    real ,dimension(nc) :: c=0
    ! double precision ,dimension(lwrk) :: wrk
    real ,dimension(lwrk) :: wrk=0
    integer, dimension(1008) :: iwrk=0
    double precision, dimension(lx-1:rx+1) :: v=0
    real, dimension(N+2) :: u=0,x=0,w=1.0
    real :: s=0
    real , dimension(1008) :: t=0
    real :: fp=0
    
    errorFlag=0 !Error flag is lowered initially.
    open(file='data/phiOG.dat',unit=101)
    open(file='data/phiSmooth.dat',unit=102)

    do time=0,1


    !--------Check zeros of original and save them to zeroArray
        call find_zeros(phi(:,time),zeroArray)

        !Smooth the very close zeros like wrinkles on the kink. (Passive smoothing)
        call zeroSmoother(zeroArray,zeroArrayPerm)

        !Set the smoothing parameter according to number of zeros.
        if (size(zeroArray)<=10) s=15 
        if (size(zeroArray)>10 .and. size(zeroArray)<18) s=50
        if (size(zeroArray)>=18) s=100

    
    !--------------------------Smooth the data-------------------------!
        !using pbc tells us rx+1=lx, but this doesn't tell us phi(rx)=phi(lx)
        !where they are equal to each other is where they are actually connected.
        !phi(rx+1/2)=phi(lx-1/2) which is midpoint between phi(rx) and phi(lx)
        x(2:N+1)=phi(:,time) !!double to single change
        x(1)=(phi(rx,time)+phi(lx,time))/2
        x(N+2)=(phi(rx,time)+phi(lx,time))/2

        do j=lx,rx
            v(j)=dx*j!+(-N/2+2)
        enddo
        v(lx-1)=lx*dx-dx/2
        v(rx+1)=rx*dx+dx/2
        u=v !!maybe be more smart here. 
        
        !-Conditions to be satisfied before calling clocur
        call clocurCheck(iopt,ipar,idim,m,u,mx,x,w,k,s,nest,nn,& !Check if everything we send up to standard
                        t,nc,c,fp,wrk,lwrk,iwrk,ier)
        !-Smooth with fitpack spline
        call clocur(iopt,ipar,idim,m,u,mx,x,w,k,s,nest,nn,&      !B-spline representation
                    t,nc,c,fp,wrk,lwrk,iwrk,ier) 
        print*,"ier:",ier   !Error code of smoothing subroutine
        call curev(idim,t,nn,c,nc,k,u,m,x,mx,ier) !Evalutation of the function using B-spline rep.

        
        !Write the original and smoothed data
        do j=lx,rx
            write(101,*)phi(j,time)
            i=j+rx+1
            write(102,*) x(i)
        enddo

        ! x is the smooted data, we need to find zeros of it for approximate position of "kinks".
        xTemp(:)=x(2:N+1)    !!single to double conversion
        call find_zeros(xTemp,zeroArraySmooth)

        !Smooth the very close zeros like wrinkles on the kink. (Passive smoothing)
        call zeroSmoother(zeroArraySmooth,zeroArrayPermSmooth)


        
    !----Match the zeros of smoothed and original
        call zerosMatch(zeroArrayPerm,zeroArrayPermSmooth,zeroFinal,errorFlag)
        if (errorFlag==1) return

    !---Save the matched zeros to distinct arrays
        if(time==0) then
            zerost0=zeroFinal   !save t=time_steps-1 to zerost0
        else 
            zerost1=zeroFinal   !save t=time_steps to zerost1
        endif
        
        !Save memory
        deallocate(zeroArrayPerm,stat=ierr)
            if(ierr /= 0) print*, "Deallocation ERROR!"
        deallocate(zeroArray,stat=ierr)
            if(ierr /= 0) print*, "Deallocation ERROR!"
        deallocate(zeroArraySmooth,stat=ierr)
            if(ierr /= 0) print*, "Deallocation ERROR!"
        deallocate(zeroArrayPermSmooth,stat=ierr)
            if(ierr /= 0) print*, "Deallocation ERROR!"
        deallocate(zeroFinal,stat=ierr)
            if(ierr /= 0) print*, "Deallocation ERROR!"


    enddo

!-----------------------------Find the kinks--------------------------!
    !-----Check if these arrays contain the similar roots and clean if there are mismatches
        call zeros_check(zerost0,zerost1,errorFlag)
        if (errorFlag==2) return

        !Zeros are cleaned and matched for different time steps
        !Now check these zeros for kinks
        call kinkIdentifier(zerost0,zerost1,kinks,kinks0)


    !------Velocities of kinks------!

        !--Snapshotting criteria--!
        if (int(time_steps/nsnaps)==0) then !interval; record once out of how many time steps
            timeinterval=1                      !if nsnaps>time_steps==>int(time_steps/nsnaps)=0
        else                                !this makes sure to avoid problem with mod function later
            timeinterval=int(time_steps/nsnaps) 
        endif

        allocate(kinksVel(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"
        !calculate velocities and store
        do j=1,size(kinks)
            kinksVel = [kinksVel, (kinks(j)-kinks0(j))/(timeinterval*dt)]
        enddo
        
    !------Record the found kinks------!
        open(file="data/kinks.dat",unit=1267)
        write(1267,*)"Number of Kinks:"
        write(1267,*)size(kinks)
        write(1267,*)"The positions of kinks:"
        do j=1,size(kinks)
            write(1267,*)kinks(j)
        enddo
        write(1267,*)"The velocities of kinks:"
        do j=1,size(kinksVel)
            write(1267,*)kinksVel(j)
        enddo
        write(1267,*) "s=",s
        close(unit=1267)
       
        ! print*,"----------------------------"
        ! if (size(kinks)>1) then
        !     print*,"Number of Kinks: ",size(kinks)
        ! else
        !     print*,"Number of Kinks: ",0
        ! endif
        ! print*,"----------------------------"

    
    return
    end