program photonkink
implicit none
!============================================================================!
!~~~~======================== Initial conditions ========================~~~~!
!============================================================================!
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: phi, dphidt, psi, dpsidt  !Fields and their time and space derivatives
double precision , dimension(2,lx:rx,lx:rx,0:1) :: z, dzdt           !CQC matrices related to the quantum field
double precision , dimension(lx:rx) ::  meanphiSqINF                 !<phi_q^2> at t=0 used for renormalization
integer :: j,k, t
integer :: zero_counter
integer :: t1,t2,rate          !CPU TIMER TESTING
logical :: secondLeap 
double precision :: totalE

!Changing Gaussians Parameters; g_amp loop variables and dir identifiers
double precision :: vel, amp 
integer :: ivel, iamp
character(20) ::dirVel , dirAmp
character(20) :: velFolder, ampFolder
integer :: kink_flag=0      !! Raise the flag the first time we encounter a zero.

!CPU timer start
call system_clock(count_rate=rate)
call system_clock(count=t1)

call execute_command_line('mkdir -p dataAll')
call chdir('dataAll')

!--Print Info on Terminal--!
print*,"Number of lattice points:",N
print*,"Size of lattice:",L
print*,"Lattice Spacing dx:",dx
print*,"Time Spacing dt:",dt
print*,"Number of time steps:",time_steps

!----------Search for kinks with changing velocity and amplitude------------!
do ivel=2,3

    !Set the velocity of Psi Gaussians
    vel =  0.05d0*dble(ivel)
    !Create the directories for specific velocity entries
    write(dirVel,'(F4.2)')vel
    velFolder='vel='//trim(adjustl(dirVel))
    call execute_command_line('mkdir -p '//velFolder)
    call chdir(velFolder)
    
    do iamp=10,11

        !Set the amplitude of Psi Gaussians
        amp =  0.5d0*dble(iamp)
        !Create the directories for specific amplitude entries
        write(dirAmp,'(F4.1)')amp
        ampFolder='amp='//trim(adjustl(dirAmp))
        call execute_command_line('mkdir -p '//ampFolder)
        call chdir(ampFolder)
        call execute_command_line('mkdir -p data')
        call execute_command_line('mkdir -p data/energies')


        !============================================================================!
        !~~~~========================== The main part ===========================~~~~!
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
            interval=1                      !if nsnaps>time_steps==>int(time_steps/nsnaps)=0
        else                                !this makes sure to avoid problem with mod function later
            interval=int(time_steps/nsnaps) 
        endif


        !--Write Info For Graphs--!
        write(4,*) lx               !left hand of the discrete space
        write(4,*) rx               !right hand of the discrete space
        write(4,*) dx               !lattice spacing
        write(4,*) time_steps       !Number of time steps
        write(4,*) dt               !Time spacing
        write(4,*) nsnaps           !Number of snapshots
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


            !~~update for the next time step~~!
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
                if(mod(t,interval)==0) then
                    write(1,*) phi(j,1)
                    write(2,*) psi(j,1)
                    ! write(5,*) dphidt(j,1)
                endif    


            enddo

            !~~~ Energy Calculation (snapshot) ~~~!
            if(mod(t,interval)==0) then
                call energy(phi,dphidt,psi,dpsidt,z,dzdt,meanphiSqINF,totalE)
                write(3,*)totalE
            endif

            !---Testing finding zeros---!
            call find_zeros(phi,zero_counter,kink_flag)

        enddo 

        !Closing data files
        close(unit=1)
        close(unit=2)
        close(unit=3)
        close(unit=4)
        close(unit=20)
        close(unit=21)

        !! If kink_flag is raised then show the velocity and amplitude and stop the program.
        if (kink_flag.eq.1)then
            print*,"Found a possible kink for velocity: ",vel
            open(file='kinkFound.dat',unit=900)
            write(900,*)"Found a possible kink for velocity: ",vel
            close(900)
            kink_flag=0
        endif

        !Go back to main data directory
        call chdir('..')

    enddo

    !Go back to main data directory
    call chdir('..')

enddo

!CPU timer end
call system_clock(count=t2)
print*, 'cpu time:  ', real(t2-t1)/real(rate)

end program