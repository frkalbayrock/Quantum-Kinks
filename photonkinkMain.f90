program photonkink
implicit none
include 'mpif.h'
!============================================================================!
!~~~~======================== Initial conditions ========================~~~~!
!============================================================================!
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt, psi, dpsidt  !Fields and their time and space derivatives
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt           !CQC matrices related to the quantum field
double precision , dimension(lx:rx) ::  meanphiSqINF                 !<phi_q^2> at t=0 used for renormalization
integer :: j,k,t,i
integer :: zero_counter
integer :: t1,t2,rate          !CPU TIMER TESTING
logical :: secondLeap 
double precision :: totalE
! double precision , dimension(lx:rx,0:1) :: phiLast2                 !Phi-field values at the last two snapshots
                                                                    !To be used in findKink sub.
!Changing Gaussians Parameters; g_amp loop variables and dir identifiers
double precision :: vel, amp 
integer :: ivel, iamp
character(20) ::dirVel , dirAmp
character(20) :: velFolder, ampFolder
!Kink spotter parameters
integer :: kink_flag=0, kink_flag2=0        !! Raise the flag the first time we encounter a zero.
double precision :: threshold = threshold_initial
double precision :: xjTemp = xjTrigger_initial
double precision :: fMin = fMin_initial
! double precision , allocatable , dimension(:) :: zeros
! double precision , allocatable , dimension(:,0:1) :: zeroArray 



!============================================================================!
!~~~~============================= MPI part =============================~~~~!
!============================================================================!
    
    !MPI EXCLUSIVES
    integer, parameter :: ndims = 2                       ! Topological dimension of the domain
    integer, parameter, dimension(2) :: dims = (/1, 4/)   ! Amount of cores(processes) in each dimension
    integer, parameter :: reduce_rank = 0                 !<=== for mpi_reduce and to determine a main rank
    integer ierr, nprocs, myrank
    integer cartesian_comm
    logical, parameter, dimension(2) :: periods = (/.false., .false./) !<--- periodic boundaries or not
    logical, parameter :: reorder = .false.                   !<--- probably shouldn't reoder proceses
    integer coords(ndims)                                     !<--- Coordinates (cartesian) of domain blocks 
    integer :: istatus(MPI_STATUS_SIZE)                       !<--- needed for send/recv calls
    
    !DOMAIN DECOMPOSITION
    double precision, parameter :: dx_Amp=0.5d0, dy_Vel=0.05d0           ! Lattice spacing for domain (parameter space)
    double precision, parameter :: amp_min = 1.0d0, vel_min = 0.6d0      ! Global Min of Amplitude(x) and Velocity(y) of the domain
    double precision, parameter :: amp_max = 1.0d0, vel_max = 0.95d0    ! Global Max of Amplitude(x) and Velocity(y) of the domain
    integer, parameter :: nx=nint((amp_max-amp_min)/dx_Amp+1)       ! Number of cells in x-direction in parameter space
    integer, parameter :: ny=nint((vel_max-vel_min)/dy_Vel+1)       ! Number of cells in y-direction in parameter space              
    double precision x_corner, y_corner                       ! Coordinates of local left bottom corner of the block
    double precision , dimension(nx/dims(1), ny/dims(2)) :: x_Amp, y_Vel  ! Cartesian coordinates of cells 
                                                                          ! Size in each dimension is the number of cells 
                                                                          ! for each process
    
    
    !~~~~=== Setting and Initializing MPI ===~~~~!
    call mpi_init(ierr)
    call mpi_comm_size(MPI_COMM_WORLD, nprocs, ierr)      !<--- nprocs=total number of proceses
    call mpi_comm_rank(MPI_COMM_WORLD, myrank, ierr)      !<--- myrank now is set to unique integer for each processor

    !~~~~=== Creating Cartesian Topology ===~~~~!
    call mpi_cart_create(&
            MPI_COMM_WORLD, &        !<--- original communicator
            ndims, &                 !<--- ndims = integer, number of dimensions
            dims, &                  !<--- dims(ndims) = number of proceses in each dimension
            periods, &               !<--- periods(ndims) = logical array defining boundary conditions
            reorder, &               !<--- reorder = logical, reorder or not proceses [set to .false.]
            cartesian_comm, &        !<--- new topology defined
            ierr              &      !<--- ierror = integer, error
            )

    !~~~~=== Get Cartesian Coordinates ===~~~~!
    call mpi_cart_coords(&
            cartesian_comm, &   !<--- Cartesian comunicator
            myrank, & 
            ndims, &
            coords, &           !<--- coordinates(ndims) = gives integers identifying local coordinates of a given block for myrank
            ierr            &   !<--- coords(1) = x
            )


    !--Define the physical cell coordinates in process myrank (current block)
        !Define the corner using myrank cartesian coords.
        x_corner = (amp_min - dx_Amp/2.) + dble(nx/dims(1)*coords(1))*dx_Amp
        y_corner = (vel_min - dy_Vel/2.) + dble(ny/dims(2)*coords(2))*dy_Vel

        !Then derive the rest of the cell coordinates
        do i=1,nx/dims(1)
            do j=1,ny/dims(2)
                x_Amp(i,j) = (dx_Amp/2.+x_corner) + (i-1)*dx_Amp     !x-coord. of the cell (i,j)
                y_Vel(i,j) = (dy_Vel/2.+y_corner) + (j-1)*dy_Vel     !y-coord. of the cell (i,j)
            enddo
        enddo

!============================================================================!
!~~~~============================ MAIN Part =============================~~~~!
!============================================================================!

    if(myrank==reduce_rank) then    !Do it only for 1 process

        !--CPU timer start
        call system_clock(count_rate=rate)
        call system_clock(count=t1)
    
        !--Print Info on Terminal--!
        print*,"Number of lattice points:",N
        print*,"Size of lattice:",L
        print*,"Lattice Spacing dx:",dx
        print*,"Time Spacing dt:",dt
        print*,"Number of time steps:",time_steps

    endif

    !--To make sure dataAll folder created first--!
    ! call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call execute_command_line('mkdir -p dataAll')
    call chdir('dataAll')

! !----------Search for kinks with changing velocity and amplitude------------!
do ivel=1,ny/dims(2)

    !Set the velocity of Psi Gaussians
    vel = y_Vel(1,ivel)
    !Create the directories for specific velocity entries
    write(dirVel,'(F4.2)')vel
    velFolder='vel='//trim(adjustl(dirVel))
    call execute_command_line('mkdir -p '//velFolder)
    call chdir(velFolder)

    do iamp=1,nx/dims(1)

        !Set the amplitude of Psi Gaussians
        amp = x_Amp(iamp,ivel)
        !Create the directories for specific amplitude entries
        write(dirAmp,'(F4.1)')amp
        ampFolder='amp='//trim(adjustl(dirAmp))
        call execute_command_line('mkdir -p '//ampFolder)
        call chdir(ampFolder)
        call execute_command_line('mkdir -p data')
        call execute_command_line('mkdir -p data/energies')


        !============================================================================!
        !~~~~========================== Calculation part ===========================~~~~!
        !============================================================================!

        !OPEN FILES
        open(file = 'data/phi.dat', unit = 1)
        open(file = 'data/psi.dat', unit = 2)
        open(file = 'data/energy.dat', unit = 3)
        open(file = 'data/info.dat',unit = 4)
        open(file = 'data/initial configuration_phi.dat', unit = 20)
        open(file = 'data/initial configuration_psi.dat', unit = 21)

        !--Snapshotting criteria--!
        if (int(time_steps/nsnaps)==0) then !interval; record once out of how many time steps
            timeInterval=1                      !if nsnaps>time_steps==>int(time_steps/nsnaps)=0
        else                                !this makes sure to avoid problem with mod function later
            timeInterval=int(time_steps/nsnaps) 
        endif

        !--Write Info For Graphs--!
        write(4,*) lx               !left hand of the discrete space
        write(4,*) rx               !right hand of the discrete space
        write(4,*) dx               !lattice spacing
        write(4,*) time_steps       !Number of time steps
        write(4,*) dt               !Time spacing
        write(4,*) nsnaps
        !--Print Info on Terminal for Changing Parameters--!
        print*,'--------------------------------'
        print*,"Gaussian Amplitude:" , amp        !!Changing parameter
        print*,"Gaussian Velocity:"  , vel        !!Changing parameter


        !~~~INITIAL VALUES~~~!  
        call initialConditions(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,vel,amp)

        !Initial total energy of the system
        call energy(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,totalE)
        write(3,*)totalE
        print*,"Total Initial Energy: ",totalE

        !~~~~~~~~~~~~~~~~~~~~~~TIME EVOLUTION~~~~~~~~~~~~~~~~~~~~~!
        do t=1,time_steps

            !---Leapfrog - Position Verlet Scheme---!

            !~~~~~~~First Iteration~~~~~~~!
            call fieldHalfStepEuler(0,phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF)
            !~~~~~~~Second Iteration~~~~~~~!
            call fieldLeap(phi,dphidt,psi,dpsidt,z,dzdt,secondLeap,meanphiSqINF)
            !~~~~~~~Last Step of Crank-Nicolson + Finding Phi~~~~~~~!
            call fieldHalfStepEuler(1,phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF)


            !~~~ Energy Calculation (snapshot) ~~~!
            if(mod(t,timeInterval)==0) then

                call energy(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,totalE) !!gotta check if we updated 0->1 correctly
                write(3,*)totalE

                !!We are changing these now!!
                !---Testing finding zeros---!
                ! call kinkSpotter(phi,kink_flag,kink_flag2,xjTemp,fMin,threshold,t) !!TESTING!!
                ! call kinkSpotter2(phi,kink_flag2)
                !!

            endif


            !~~update for the next time step~~!
            if (t/=time_steps) then !we don't update in the last time step
                do j=lx,rx
                    psi(j,0) = psi(j,1)
                    phi(j,0) = phi(j,1)
                    dpsidt(j,0) = dpsidt(j,1)
                    dphidt(j,0) = dphidt(j,1)
                    do k=lx,rx
                        z(1,j,k,0) = z(1,j,k,1)
                        z(2,j,k,0) = z(2,j,k,1)
                        dzdt(1,j,k,0) = dzdt(1,j,k,1)
                        dzdt(2,j,k,0) = dzdt(2,j,k,1)
                    enddo

                    !Take a snapshot of field values
                    if(mod(t,timeInterval)==0) then
                        write(1,*) phi(j,1)
                        write(2,*) psi(j,1)
                    endif    
                enddo
            endif


        enddo 

        !Check for kinks
        call findKinks(phi)

        !Closing data files
        close(unit=1)
        close(unit=2)
        close(unit=3)
        close(unit=4)
        close(unit=20)
        close(unit=21)




        ! !! If kink_flag is raised then show the velocity and amplitude.
        ! if (kink_flag.eq.1)then
        !     print*,"Found a possible kink for velocity: ",vel," amplitude: ",amp
        !     open(file='kinkFound.dat',unit=900)
        !     write(900,*)"Found a possible kink at time: ",t
        !     close(900)
        !     kink_flag=0
        ! endif
        ! !!TESTING!!
        ! if (kink_flag2.eq.1)then
        !     ! print*,"Found a possible kink for velocity: ",vel
        !     open(file='kinkFound2.dat',unit=901)
        !     write(901,*)"Found a possible kink for velocity: ",vel
        !     close(901)
        !     kink_flag2=0
        ! endif



        

        !Go back to main data directory
        call chdir('..')

    enddo

    !Go back to main data directory
    call chdir('..')

enddo

if(myrank==reduce_rank)then
    !CPU timer end
    call system_clock(count=t2)
    print*, 'cpu time:  ', real(t2-t1)/real(rate)
endif

!--Finalize MPI
call MPI_FINALIZE(ierr)
end program