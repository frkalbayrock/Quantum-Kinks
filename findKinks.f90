subroutine findKinks(phi)
    
    !This subroutine 

    use zeroKinkModule
    implicit none
    include 'parameters.inc'

    !Main variables
    double precision, dimension(lx:rx,0:1) :: phi
    integer j,time, counter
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
    integer :: iopt=0,k=3,m=N,nest=1006, ipar=1, idim=1
    integer::  lwrk=28000, nc=1006
    integer ::  mx=N
    integer ::  ier,nn
    double precision ,dimension(1006) :: c
    double precision ,dimension(28000) :: wrk
    integer, dimension(1006) :: iwrk
    double precision, dimension(lx:rx) :: v
    real, dimension(N) :: u,x,w=1.0
    real :: s
    real , dimension(1006) :: t
    real :: fp
    

    do time=0,1


    !--------Check zeros of original and save them to zeroArray
        call find_zeros(phi(:,time),zeroArray)

        !Smooth the very close zeros like wrinkles on the kink. (Passive smoothing)
        call zeroSmoother(zeroArray,zeroArrayPerm)


        ! !Set the smoothing parameter according to number of zeros.
        ! if (size(zeroArray)<=10) s=15 !!
        ! if (size(zeroArray)>10 .and. size(zeroArray)<18) s=50
        ! if (size(zeroArray)>=18) s=100
        s=50
    
    !--------------------------Smooth the data-------------------------!
        x=phi(:,time) !!double to single change

        do j=lx,rx
            v(j)=dx*j!+(-N/2+2)
        enddo
        u=v !!maybe be more smart here. 
        
        !-Conditions to be satisfied before calling clocur
        call clocurCheck(iopt,ipar,idim,m,u,mx,x,w,k,s,nest,nn,& !Check if everything we send up to standard
                        t,nc,c,fp,wrk,lwrk,iwrk,ier)
        !-Smooth with fitpack spline
        call clocur(iopt,ipar,idim,m,u,mx,x,w,k,s,nest,nn,&      !B-spline representation
                    t,nc,c,fp,wrk,lwrk,iwrk,ier) 
        print*,"ier:",ier   !Error code of smoothing subroutine
        call curev(idim,t,nn,c,nc,k,u,m,x,mx,ier) !Evalutation of the function using B-spline rep.

        !Write the data smoothed
        do j=1,N
            write(3,*) x(j)
        enddo

        ! x is the smooted data, we need to find zeros of it for approximate position of "kinks".
        xTemp(:)=x    !!single to double conversion
        call find_zeros(xTemp,zeroArraySmooth)

        print*,"OG",zeroArray
        print*,"SM",zeroArraySmooth
        !Smooth the very close zeros like wrinkles on the kink. (Passive smoothing)
        call zeroSmoother(zeroArraySmooth,zeroArrayPermSmooth)


        
    !----Match the zeros of smoothed and original
        call zerosMatch(zeroArrayPerm,zeroArrayPermSmooth,zeroFinal)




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
        !Check if these arrays contain the similar roots and clean if there are mismatches

        call zeros_check(zerost0,zerost1)


        !Zeros are cleaned and matched for different time steps
        !Now check these zeros for kinks
        call kinkIdentifier(zerost0,zerost1,kinks,kinks0)


        !Calculate velocities of kinks
        allocate(kinksVel(0),stat=ierr)
            if(ierr /= 0) print*, "Allocation ERROR!"

        !--Snapshotting criteria--!
        if (int(time_steps/nsnaps)==0) then !interval; record once out of how many time steps
            timeinterval=1                      !if nsnaps>time_steps==>int(time_steps/nsnaps)=0
        else                                !this makes sure to avoid problem with mod function later
            timeinterval=int(time_steps/nsnaps) 
        endif
        do j=1,size(kinks),2
            kinksVel = [kinksVel, (kinks(j)-kinks0(j))/(timeinterval*dt)&
                        ,(kinks(j+1)-kinks0(j+1))/(timeinterval*dt)]
        enddo
        
        !Record the found kinks !!NEEDS AN UPDATE
        open(file="data/kinks.dat",unit=1267)
        write(1267,*)"Number of Kinks:",size(kinks)
        write(1267,*)"The positions of kinks:"
        do j=1,size(kinks)
            write(1267,*),kinks(j)
        enddo
        write(1267,*)"The velocities of kinks:"
        do j=1,size(kinksVel)
            write(1267,*)kinksVel(j)
        enddo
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