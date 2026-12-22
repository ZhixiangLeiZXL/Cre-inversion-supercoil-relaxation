!!  Program MONTE: Monte-Carlo simulation of polymer chain
!!  Author: Stefan Giovan
!!
!!  Syntax:  monte parmfile simfile [-erg ergfile] [-traj trajfile] [-alex] [-homf] 
!!
!!  Last Update:
!!
!!      03/23/2015: (SMG) Program is released to group.
!!
!!

        program monte
        use forfun !module with low level functions
        use fwlc_parms !module with parameters
        use fwlc !module with functions
        implicit none

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! VARIABLE DEFINITIONS

        ! default flags (these are changed internally when/if required)
        logical :: doalex = .false.     ! calculate alexander polynomial
        logical :: dohomf = .false.     ! calculate homfly polynomial 
        logical :: dotraj = .false.     ! write tajectory to file
        logical :: doerg = .false.      ! write energy file
        logical :: doev = .false.
        logical :: dotwist = .false.
        logical :: verbose = .false.
        logical :: step = .false.
        logical :: firsthomfcall = .true.

        integer :: nargs, arglen ! number and length of arguments
        character(len=500) :: simfile ! file of runtime values
        character(len=500) :: trajfile ! file containing saved congifurations
        character(len=500) :: ergfile ! file containing saved energies
        character(len=10)  :: arg ! program arguments

        integer :: nseg        ! number of coordinates (segments)
        integer :: nconfig     ! number of configurations to save in total
        integer :: nstep       ! number of moves to make between saved configurations
        integer :: nupdate=500 ! number of attempted trial moves attempted before
                               ! updating step size limits

        integer :: itrial, ntrial   ! index of trial moves, total number of trial moves
        integer :: iensemble        ! index for members of ensemble, iensemble = itrial/nstep
        integer :: iavg             ! index used to form averages
        real(dbl) :: pdisp, prept, pcrank, pmove      ! trial move probability
        real(dbl) :: disp_lim, crank_lim              ! step size limits
        integer :: ncrank_attempt=0, ncrank_accept=0  ! # attempted/accepted trial moves
        integer :: ndisp_attempt=0, ndisp_accept=0
        integer :: nrept_attempt=0, nrept_accept=0
        integer :: nrept_genuine=0                    !  # genuine rept moves
        integer :: nrept_err1=0, nrept_err2=0         !  # 4-seg section too long /
                                                      ! 3-seg and 4-seg sections don't adjust
        real(dbl) :: paccept ! trial move acceptance rate
        integer :: movetype, pta, ptb, ndist

        real(dbl), allocatable :: rcurrent(:,:), rtrial(:,:) ! current/trial configs
        real(dbl), allocatable :: rground(:,:), coef0(:,:)   ! ground state config

        integer :: nreco !  segment aligned for reco         

        real(dbl) :: cbend, cstretch, ctwist, lambda    ! energy parameters
        real(dbl) :: utot, utrial      ! total (effective) energy
        real(dbl) :: ubend, ubtrial    ! bending energy
        real(dbl) :: uint, uinttrial   ! intrinsic bend (blow-away) energy
        real(dbl) :: utwist, utwtrial  ! twist energy
        real(dbl) :: ustretch, ustrial ! stretch energy
        real(dbl) :: dia, dlk, cm(3)   ! diameter, DeltaLK, center of mass

        integer :: nx, nx_trial ! number of knot crossings
        real(dbl), allocatable :: xdat(:,:), xdat_trial(:,:)
        real(dbl) :: wr, wr_trial       ! writhe of current/trial configs
        real(dbl) :: delta_wr           ! 
        real(dbl) :: gs                 !  square radius of gyration
        real(dbl) :: aknot, aknot_trial ! alexander polynomials
        real(dbl) :: aknot_fix          !  workaround: alex of initial configuration
        integer :: glen, glen_trial     ! gauss code length
        integer :: hlen, hlen_trial     ! homfly length
        character(len=len_gauss_max) :: gcode='', gcode_trial='' ! gauss codes
        character(len=len_homfly_max) :: homf='', homf_trial=''  ! homfly polynomials 

        real(dbl) :: rnd    ! random number [0,1)
        integer :: ierr     ! error identifer
        integer :: juxt     !  flag juxtaposed
        integer :: nrngseed ! length of rngseed
        integer, allocatable :: rngseed(:)
        integer :: i, j, k  ! generic indices

        real(dbl), allocatable :: xdat_red(:,:)     !  variables needed for reduce_crossings
        character(len=len_gauss_max) :: gcode_red   ! in UPDATE OUTPUT FILES
        integer :: nx_red, glen_red

        real(dbl) :: m1(3), m2(3), aa(3)    
        real(dbl) :: distance, distanceavg
        real(dbl) :: ubias, ubiastrial
        real(dbl) :: epsilon, radius, u0
        real(dbl) :: dubias, dubiasavg
        real(dbl) :: expdubias, expdubiasavg
  
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! SETUP SIMULATION

        ! Number of command line arguments
        nargs = command_argument_count()

        ! read parameter and simulation file
        if (nargs.lt.1) then
          write(*,*) 'ERROR: You must supply the input file'
          stop
        else
          call get_command_argument(1,simfile)
          write(*,*) 'Input file: ',trim(simfile)
          call read_sim_file()
        endif

        ! get other arguments
        do i=2,nargs
          call get_command_argument(i,arg)
          if (trim(arg).eq.'-v') verbose=.true.
          if (trim(arg).eq.'-s') step=.true.
          if (trim(arg).eq.'-alex') doalex=.true.
          if (trim(arg).eq.'-homf') dohomf=.true.
          if (trim(arg).eq.'-traj') then
            call get_command_argument(i+1,trajfile)
            dotraj=.true.
            write(*,*) 'Saving configurations to: ',trim(trajfile)
          elseif (trim(arg).eq.'-erg') then
            call get_command_argument(i+1,ergfile)
            doerg=.true.
            write(*,*) 'Writing energies to: ',trim(ergfile)
          endif
        enddo
        
        if (dia.gt.0._dbl) then
          write(*,*) 'Excluding chain overlap: diameter/b0=', dia
          doev=.true.
        endif

        if (ctwist.gt.0._dbl) then
          write(*,*) 'Tortional energy enabled: DeltaLk = ', dlk 
          dotwist=.true.
        endif

        ntrial = nstep*nconfig
        if (ntrial.lt.10*nupdate) then
          write(*,*) 'Warning: not enough trial moves will be made'
          write(*,*) ' to update step size limits.'
        endif

        ! calculate energy of initial configuration        
        call energy(rcurrent,utot,uint,ubend,ustretch,utwist,ubias,wr,nx,xdat)  

        ! check for segment overlap
        if (doev) then
           ierr=0
           call check_ev(rcurrent,0,ierr)
           if (ierr.gt.0) then
              write(*,*) 'ERROR: Initial configuration violates EV'
              stop
           endif
        endif
               
        ! calculate knot-type of initial configuration
        if (doalex) then
          aknot = alex(nx,xdat)
          aknot_fix = aknot  !  workaround: alex of initial configuration
          write(*,*) 'Initial Alexander Product: ', aknot
        endif
                
        if (dohomf) then
          call gauss_code(nx,xdat(:,1:nx),glen,gcode)
          ! call homfly(glen,gcode(1:glen),hlen,homf)         ! homfly
          call homfly(glen,gcode(1:glen),hlen,homf,.true.)          
          write(*,*) 'Initial homfly: ', homf(1:hlen)
        endif

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! MONTE CARLO ITERATION

        do itrial = 1,ntrial
          if (step) read(*,*)
          ierr=0

          !  workaround: check if knot type jumped
          if (doalex) then
             aknot = alex(nx,xdat)   ! calculate alex of current configuration
             if (abs(aknot_fix-aknot).gt.0.001_dbl) then   ! knot type jumped
                open(15,file=trim(ergfile),position='append')
                write(15,*) 'Jump @ itrial, alex_fix, alex', itrial, aknot_fix, aknot
                close(15) 
                call read_sim_file_saved()   ! read saved config in sim file
                cycle  ! next Monte Carlo iteration with saved config as new 'current'
             endif   
          endif 
          ! END  workaround
          
          ! UPDATE TRIAL MOVE STEP SIZES
          !  reptation moves don't have step size, nothing to update
          
          ! update crankshaft limit
          if (ncrank_attempt.ge.nupdate) then
            paccept = dble(ncrank_accept)/dble(ncrank_attempt)
            if (paccept>0.7_dbl) then
              crank_lim = crank_lim*1.15_dbl
              !if (verbose) then
              !  write(*,*) 'Crankshaft Limit increased to: ', crank_lim
              !endif
            elseif (paccept<0.5_dbl) then
              crank_lim = crank_lim*0.95_dbl
              !if (verbose) then
              !  write(*,*) 'Crankshaft Limit decreased to: ', crank_lim
              !endif
            endif
            ncrank_accept = 0
            ncrank_attempt = 0
          endif

          ! update displacement limit
          if (ndisp_attempt.ge.nupdate) then
            paccept = dble(ndisp_accept)/dble(ndisp_attempt)
            if (paccept>0.7_dbl) then
              disp_lim = disp_lim*1.15_dbl
              !if (verbose) then
              !  write(*,*) 'Displacement Limit increased to: ', disp_lim
              !endif
            elseif (paccept<0.5_dbl) then
              disp_lim = disp_lim*0.95_dbl
              !if (verbose) then
              !  write(*,*) 'Displacement Limit decreased to: ', disp_lim
              !endif
            endif
            ndisp_accept = 0
            ndisp_attempt = 0
          endif

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~          
! UPDATE OUTPUT FILES

          if (mod(itrial,nstep).eq.0) then     ! member of ensemble? 
            iensemble = itrial/nstep           ! index for members of ensemble

            ! recenter
            cm = sum(rcurrent,2)/dble(nseg)
            do i = 1,nseg
              rcurrent(:,i) = rcurrent(:,i)-cm
            enddo

            ! update simfile 
            ! call write_sim_file()
            call write_sim_file()      !  workaround: alex of initial configuration

            !  calculate square radius of gyration
            ! gs = 0.0_dbl
            ! do i = 1,nseg
            !    gs = gs + sum(rcurrent(:,i)**2)
            ! enddo
            ! gs = gs / dble(nseg)
            
            call find_crossings(nseg,rcurrent,nx,xdat)
            if (dohomf) then             ! calculate homfly of current configuration 
               if (nx.lt.15) then
                  call gauss_code(nx,xdat(:,1:nx),glen,gcode)
                  call homfly(glen,gcode(1:glen),hlen,homf,.false.)
               else                      ! attempt to reduce number of crossings
                  call reduce_crossings(nseg,rcurrent,nx_red,xdat_red)             ! reduce_crossings may cause           
                  call gauss_code(nx_red,xdat_red(:,1:nx_red),glen_red,gcode_red)  ! incorrect result of homfly 
                  call homfly(glen_red,gcode_red(1:glen_red),hlen,homf,.false.)
               endif
            endif
            aknot = alex(nx,xdat)               ! calculate alex of current configuration 
            wr = writhe(nseg,rcurrent,nx,xdat)  ! calculate writhe of current configuration

            
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            nreco = 58
            m1 = rcurrent(:,1)
            m2 = rcurrent(:,nreco)
            aa = m2-m1
            distance = sqrt(sum(aa**2))  ! distance between reco sites

            epsilon = 200.0_dbl          ! bias potential
            radius = 5.0_dbl
            u0 = - epsilon / (3.0_dbl * radius)
            if (distance<radius) then     
              ubias = u0
            else
              ubias = - epsilon * radius**2 / (3.0_dbl * distance**3) &
                    & + epsilon * radius / distance**2  &
                    & - epsilon / distance
            endif   
            dubias = ubias - u0
            expdubias = exp(dubias)
          
            !!!!! update averages
            if (iensemble.le.1000) then         ! ignore first 1000 members of ensemble in averages 
               distanceavg = 0.0
               dubiasavg = 0.0
               expdubiasavg = 0.0
            else if (iensemble.eq.1001) then    ! first member of ensemble considered in averages
               distanceavg = distance
               dubiasavg = dubias
               expdubiasavg = expdubias
            else   
               iavg = iensemble - 1001          ! iavg = 1,2,3,... # members in previous average
               distanceavg = iavg*distanceavg/(iavg+1) + distance/(iavg+1)       ! update average of distance
               dubiasavg = iavg*dubiasavg/(iavg+1) + dubias/(iavg+1)             ! update average of U_bias(r)-u0
               expdubiasavg = iavg*expdubiasavg/(iavg+1) + expdubias/(iavg+1)    ! update average of exp[U_bias(r)-u0]
            endif
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  


            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
            ! Check if segments are juxtaposed and return knot type of reco'd configuration
            ! straight G-segments are implemented in subroutine wlc_energy in fwlc.f90

            juxt=0
            call check_juxt_reco(rcurrent,juxt)
            if (juxt.gt.0) then             ! if juxtaposed, define rtrial to find knot type of reco'd configuration

               !  calculate homfly of current configuration if juxtaposed
               if (dohomf) then
                  call gauss_code(nx,xdat(:,1:nx),glen,gcode)
                  ! call homfly(glen,gcode(1:glen),hlen,homf)         ! homfly
                  call homfly(glen,gcode(1:glen),hlen,homf,.true.)          
               endif

               nreco = 58
               rtrial(:,nreco)   = rcurrent(:,1)             ! renumber rtrial  
               rtrial(:,nreco+1) = rcurrent(:,nseg)          ! no modification needed for 2 -> 4 reco segments 
               do k=1,nseg-nreco-2
                  rtrial(:,nseg-k) = rcurrent(:,nreco+k+1)
               enddo
               rtrial(:,nseg)   = rcurrent(:,nreco+1)
               rtrial(:,1)      = rcurrent(:,nreco)
               do k=2,nreco-1
                  rtrial(:,k) = rcurrent(:,k)
               enddo
             
               !  include homfly
               call find_crossings(nseg,rtrial,nx_trial,xdat_trial)  ! calculate homfly of passed configuration
               ierr=0
               call check_homf(ierr)
               if (ierr.gt.0) then
                  if (verbose) then
                    write(*,*) 'Iter:', itrial, ' Movetype:', movetype, ' Failed (HOMF)'
                  endif
               endif
               aknot_trial = alex(nx_trial,xdat_trial)             ! calculate alex of passed configuration 
               wr_trial = writhe(nseg,rtrial,nx_trial,xdat_trial)  ! calculate writhe of passed configuration
               delta_wr = wr_trial - wr      

               ! screen output
               if (verbose) then
                  write(*,*) 'Iteration Juxtaposed, distance, wr, delta_wr, alex current, alex passed', &
                       & iensemble, distance, wr, delta_wr, aknot, aknot_trial
               endif

               ! save current and juxtaposed configuration to trajectory file
               if (dotraj) then
                  open(14,file=trim(trajfile),position='append')
                  ! write(14,'(3I10,4F20.12,A5,A)') iensemble, juxt, nreco, wr, delta_wr, &    
                  !     & aknot, aknot_trial, '     ', homf_trial(1:hlen_trial)
                  !
                  write(14,'(3I10,4F20.12)') iensemble, juxt, nreco, wr, delta_wr, &
                       & aknot, aknot_trial
                  !
                  !write(14,'(3I10,8F20.8)') iensemble, juxt, nreco, distance, distanceavg, dubiasavg, &
                  !     & expdubiasavg, wr, delta_wr, aknot, aknot_trial
                  !
                  write(14,'(3ES25.15)') (rcurrent(:,i),i=1,nseg)
                  write(14,*)
                  !!!!!!!
                  write(14,'(3ES25.15)') (rtrial(:,i),i=1,nseg)
                  write(14,*)
                  write(14,*)
                  write(14,*)
                  !!!!!!
                  close(14)
               endif 
                 
               ! write data file
               if (doerg) then
                  open(15,file=trim(ergfile),position='append')
                  !!! write(15,'(3I10,4F20.12,A5,A)') iensemble, juxt, nreco, wr, delta_wr, &
                  !!!     & aknot, aknot_trial, '     ', homf_trial(1:hlen_trial)
                  !
                  !
                  !write(15,'(3I10,4F20.12,A5,A)') iensemble, juxt, nreco, wr, delta_wr, &
                  !     & aknot, aknot_trial
                  !

                  !write(15,'(3I10,8F20.8,A5,A)') iensemble, juxt, nreco, distance, distanceavg, dubiasavg, &
                  !     & expdubiasavg, wr, delta_wr, aknot, aknot_trial, '     ', homf_trial(1:hlen_trial)

                  ! save homfly of current and trial if juxtaposed
                  write(15,'(3I10,8F20.8,A5,A,A5,A)') iensemble, juxt, nreco, distance, distanceavg, dubiasavg, &
                       & expdubiasavg, wr, delta_wr, aknot, aknot_trial, '     ', homf(1:hlen), &
                       & '     ', homf_trial(1:hlen_trial)

                  ! space b/w aknot_trial and homf(1:hlen) should be exactly 5 blanks 
                  ! to make output compatible with find_chiral_knots.f90
                  ! endif
                  close(15)
               endif            
            endif ! endif for if (juxt.gt.0) then  

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! output if not juxtaposed
            if (juxt.eq.0) then             ! not juxtaposed
               if (verbose) then
                  ! write(*,*) 'iensemble, wr, alex, homfly', &                          skip homfly
                  ! & iensemble, wr, aknot, homf(1:hlen)
                  !
                  !write(*,*) 'iensemble, <distance>, <dubias>, <exp(dubias)>, &
                  !     & wr, alex, crank, disp, rept', &
                  !     & iensemble, distanceavg, dubiasavg, expdubiasavg, &
                  !     & wr, aknot, ncrank_accept, ndisp_accept, nrept_accept
                  !
                  write(*,'(A,I10,8F20.8)') 'iensemble, distance, <distance>, <dubias>, <exp(dubias)>, wr, alex', &
                       & iensemble, distance, distanceavg, dubiasavg, expdubiasavg, wr, aknot
               endif

               ! write data file
               if (mod(itrial,(1000*nstep)).eq.0) then  ! save every 1000th non-juxtaposed configurations to erg file
                  if (doerg) then
                     open(15,file=trim(ergfile),position='append')
                        write(15,'(3I10,6F20.8)') iensemble, juxt, nreco, distance, distanceavg, dubiasavg, &
                          & expdubiasavg, wr, aknot
                     close(15)    
                  endif 
               endif  
               !   if (doerg) then
               !      open(15,file=trim(ergfile),position='append')
               !      write(15,'(2I10,2F20.12,A5,A)') iensemble, juxt, wr, aknot, '     ', homf(1:hlen)
               !      close(15)
               !   endif
               ! 
               ! save current configuration to trajectory file 
               !if (dotraj) then
               !   open(14,file=trim(trajfile),position='append')
               !   write(14,'(I10,A)') iensemble, '   not juxtaposed'
               !   write(14,'(3ES25.15)') (rcurrent(:,i),i=1,nseg)
               !   write(14,*)
               !   write(14,*)
               !   close(14)
               !endif 
            endif 
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

          endif       ! endif (mod(itrial,nstep).eq.0)

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! MAKE A TRIAL MOVE

 800      rtrial = rcurrent
          call random_number(pmove) ! pick a trial move type
          if (pmove.lt.pcrank) then
            ! Do crankshaft
            movetype = 1
            ncrank_attempt = ncrank_attempt+1
            pta = randi(1,nseg)
            ndist = randi(2,nseg/2)
            ptb = pta+ndist
            if (ptb.gt.nseg) ptb=ptb-nseg
            call crankshaft(nseg,rtrial,pta,ptb,randr(-crank_lim,crank_lim))
          elseif (pmove.lt.pcrank+pdisp) then 
            ! Do displacement
            movetype = 2
            ndisp_attempt = ndisp_attempt+1
            pta = randi(1,nseg)
            ndist = randi(2,nseg/2)
            ptb = pta+ndist
            if (ptb.gt.nseg) ptb=ptb-nseg
            call displace(nseg,rtrial,pta,ptb,randr(0._dbl,disp_lim)) 
          elseif (pmove.lt.pcrank+pdisp+prept) then
            !  Do reptation
            movetype = 3
            nrept_attempt = nrept_attempt+1
            pta = randi(1,nseg)                ! pta = is, start of original 3-seg section
            ndist = randi(6,nseg-6)
            ptb = pta+ndist                    ! ptb = il, start of original 4-seg section
            if (ptb.gt.nseg) ptb=ptb-nseg
            ierr=0
            call reptation(nseg,rtrial,pta,ptb,ierr)  ! new subroutine in fwlc.f90
            if (ierr.ne.0) then                ! error => attempted rept move not genuine      
               if (ierr.eq.1) then
                  nrept_err1 = nrept_err1 + 1  ! 4-seg section too long for 3-seg section
               else
                  nrept_err2 = nrept_err2 + 1  ! 3-seg and 4-seg section lengths don't adjust
               endif   
               goto 800                        ! make another trial move 
            endif
            nrept_genuine = nrept_genuine + 1  ! no error => attempted rept move is genuine 
          else   ! should never happen
            write(*,*) 'ERROR: No trial move chosen!'
            stop
          endif

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! ACCEPT/REJECT TRIAL CONFIGURATION

          ! calculate energy of trial configuration
          call energy(rtrial,utrial,uinttrial,ubtrial,&
          &ustrial,utwtrial,ubiastrial,wr_trial,nx_trial,xdat_trial)
          ! metropolis criterion        
          call random_number(rnd)
          if (exp(utot-utrial).lt.rnd) then
            !if (verbose) then
            !  write(*,*) 'Iter:', itrial, ' Movetype:', movetype, ' Failed (Energy)'
            !endif
            cycle  ! next Monte Carlo iteration with previous 'current'
          endif
            
          ! Check for segment overlap (ev)
          if (doev) then
            ierr=0
            call check_ev(rtrial,movetype,ierr)
            if (ierr.gt.0) then
              !if (verbose) then
              !  write(*,*) 'Iter:', itrial, ' Movetype:', movetype, ' Failed (EV)'
              !endif
              cycle ! next Monte Carlo iteration with previous 'current'
            endif
          endif

          ! check for changes in knot-type using Alexander polynomial  
          if (doalex) then
            aknot_trial = alex(nx_trial,xdat_trial(:,1:nx_trial))
            if (abs(aknot-aknot_trial).gt.0.001_dbl) then
              ! if (verbose) then
              !   write(*,*) 'Iter:', itrial, ' Movetype:', movetype, ' Failed (ALEX)'
              ! endif
              cycle ! next Monte Carlo iteration with previous 'current'
            endif
          endif

          ! check for changes in knot-type using HOMFLY polynomial
          if (dohomf) then
            ierr=0 
            call check_homf(ierr)
            if (ierr.gt.0) then
              !if (verbose) then
              !  write(*,*) 'Iter:', itrial, ' Movetype:', movetype, ' Failed (HOMF)'
              !endif
              cycle ! next Monte Carlo iteration with previous 'current'
            endif
          endif

          ! TRIAL MOVE HAS BEEN ACCEPTED - SAVE AS NEW CURRENT
          ! if (verbose) then
          !   write(*,*) 'Iter:', itrial, ' Movetype:', movetype, ' PASSED'
          ! endif
          if (movetype.eq.1) then
            ncrank_accept = ncrank_accept+1
          elseif (movetype.eq.2) then
            ndisp_accept = ndisp_accept+1
          elseif (movetype.eq.3) then
            nrept_accept = nrept_accept+1
          endif
          rcurrent = rtrial
          utot = utrial
          ubend = ubtrial
          uint = uinttrial
          ustretch = ustrial
          utwist = utwtrial
          ubias = ubiastrial   !  
          wr = wr_trial
          nx = nx_trial
          xdat = xdat_trial
          glen = glen_trial
          gcode = gcode_trial
            
        enddo   ! next Monte Carlo iteration with accepted trial move as new 'current'
        
! END MONTE CARLO ITERATION        
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! SUBROUTINES

        contains

!------------------------------------------------------------------------------

        subroutine read_sim_file()
        implicit none
        integer :: nk, krand(50), sec
        real(dbl) :: psum
        open(13,file=trim(simfile))
        read(13,*) nseg                         ! line 1

        ! allocate
        allocate(rground(3,nseg), rcurrent(3,nseg), rtrial(3,nseg))
        allocate(coef0(6,nseg))
        allocate(xdat(4,nseg*nseg),xdat_trial(4,nseg*nseg))
        allocate(xdat_red(4,nseg*nseg))

        read(13,*) nconfig, nstep               ! 2
        read(13,*) dlk, dia                     ! 3
        read(13,*) cbend, cstretch, ctwist      ! 4
        read(13,*) lambda                       ! 5
        read(13,*) pcrank, pdisp, prept         ! 6
        read(13,*) ! blank                      ! 7
        read(13,*) ! blank                      ! 8
        read(13,*) (rground(:,i), i=1,nseg)     ! 9->nseg+8
        read(13,*) ! blank                      ! nseg+9
        read(13,*) ! blank                      ! nseg+10
        read(13,*) nk, krand(1:nk)              ! nseg+11
        read(13,*) ! blank
        read(13,*) crank_lim, disp_lim
        read(13,*) ! blank
        read(13,*) (rcurrent(:,i), i=1,nseg)
        close(13)

        ! set RNG seed
        call random_seed(size=nrngseed)
        allocate(rngseed(nrngseed))
        if (nk.eq.1.and.krand(1).eq.-1) then        
          call system_clock(sec)
          rngseed(:) = abs( mod((sec*181)*((getpid()-83)*359), 104729) )
        elseif (nk.eq.1.and.krand(1).ne.-1) then
          rngseed(:) = krand(1)
        elseif (nk.eq.nrngseed) then 
          rngseed = krand(1:nk)
        elseif (nk.ne.nrngseed) then
          write(*,*) 'RNG seed length has changed for this system'
          write(*,*) 'Change the seed to a scalar and restart'
          stop
        endif
        call random_seed(put=rngseed)

        ! normalize trial move probabalities
        psum = pcrank+pdisp+prept ! sum of trial move probabilities
        pcrank = pcrank/psum ! normalized
        pdisp = pdisp/psum ! normalized
        prept = prept/psum ! normalized

        ! get ground state coef
        call get_coef(nseg,rground,coef0)

        end subroutine read_sim_file

!------------------------------------------------------------------------------

        subroutine write_sim_file()
        implicit none
        integer :: i
        call random_seed(get=rngseed)
        open(13,file=trim(simfile))
        do i = 1,nseg+10
          read(13,*)
        enddo
        write(13,*) nrngseed, rngseed
        write(13,*) '! Trial Move Displacement Limits [crank_lim, disp_lim]'
        write(13,'(2ES25.15)') crank_lim, disp_lim
        write(13,*) '! Current Configuration'
        write(13,'(3ES25.15)') (rcurrent(:,i), i=1,nseg)
        close(13)
        end subroutine write_sim_file

!------------------------------------------------------------------------------

        ! workaround: read saved config in sim file
        subroutine read_sim_file_saved()
        implicit none
        integer :: i
        open(13,file=trim(simfile))
        do i = 1,nseg+14
          read(13,*)
        enddo
        read(13,*) (rcurrent(:,i), i=1,nseg)
        close(13)
        end subroutine read_sim_file_saved

!------------------------------------------------------------------------------

        subroutine energy(r,u,ui,ub,us,utw,ubs,wr,nx,xdat)
        implicit none
        real(dbl), intent(in) :: r(3,nseg)
        real(dbl), intent(out) :: u, ui, ub, us, utw, ubs 
        integer, intent(out) :: nx 
        real(dbl), intent(out) :: wr, xdat(4,nseg*nseg)
        nx=0
        xdat=0
        wr=0
        if (doalex.or.dohomf.or.dotwist) then
          call find_crossings(nseg,r,nx,xdat)
        endif
        if (dotwist) then
          wr = writhe(nseg,r,nx,xdat)
        endif
        call wlc_energy(nseg,r,coef0,cbend,cstretch,ctwist,lambda,dlk,wr,&
       &u,ui,ub,us,utw,ubs)  
        end subroutine energy

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  check if chain passes through hairpin G-segment

        subroutine check_juxt_hairpin(r,juxt)   ! return juxt=1 if chain passes
                                                ! through hairpin-triangle N-1,1,3
        implicit none
        real(dbl), intent(in) :: r(3,nseg)
        integer, intent(out) :: juxt
        integer :: i
        real(dbl) :: p1(3), p2(3), p3(3), p4(3), p5(3)

        juxt=0

        p1=r(:,nseg-1)
        p2=r(:,1)
        p3=r(:,3)
        do i=4,nseg-3  ! check segments i for passing through triangle
           p4=r(:,i)
           p5=r(:,i+1)
           if (segment_intersect_triangle(p1,p2,p3,p4,p5).eq.1) then
              juxt=1   ! segment i juxtaposes
              return
           endif
        enddo
        end subroutine check_juxt_hairpin
      
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
!  check if chain is aligned for reco
        
        subroutine check_juxt_reco(r,juxt)          ! return juxt=1 if segments (N-1)N123  
                                                    ! are aligned with (n-2)(n-1)n(n+1)(n+2) 
        implicit none
        real(dbl), intent(in) :: r(3,nseg)
        integer, intent(out) :: juxt                ! flag for aligned
                                                
        integer :: nreco
        real(dbl) :: p1(3), p2(3), p3(3), p4(3)
        real(dbl) :: m1(3), m2(3)
        real(dbl) :: aa(3)
        real(dbl) :: bbbb(3), cccc(3)
        real(dbl) :: bb(3), bbprime(3), cc(3), ccprime(3)
        real(dbl) :: n1(3), n2(3)
        real(dbl) :: beta(3), gamm(3)
        real(dbl) :: distance, dist13, dist14, dist23, dist24
        real(dbl) :: n1mag, n2mag
        real(dbl) :: dot1, dot2, dot3, dot4
        
        juxt=0

        nreco = 58  ! reco site
        
        m1 = r(:,1) 
        m2 = r(:,nreco) 
        
        p1 = r(:,nseg-1)
        p2 = r(:,3)
        p3 = r(:,nreco-2)
        p4 = r(:,nreco+2)

        aa = m2-m1 
        distance = sqrt(sum(aa**2))
        if (distance>3.0_dbl*dia) then      ! max distance = 3 dia
           return
        endif
        dist13 = sqrt(sum((p1-p3)**2))
        dist14 = sqrt(sum((p1-p4)**2))
        dist23 = sqrt(sum((p2-p3)**2))
        dist24 = sqrt(sum((p2-p4)**2))
        if (dist14<dist13 .or. dist23<dist24) then  ! segments parallel aligned (instead of antiparallel)?
           return                                   ! no
        endif   
        if (dist23<dist13 .or. dist14<dist24) then  ! segments parallel aligned?
           return                                   ! no
        endif

        bbbb = p2-p1          ! B
        bb = m1-p1            ! b
        bbprime = p2-m1       ! b'
        cccc = p4-p3          ! C
        cc = p4-m2            ! c
        ccprime = m2-p3       ! c'
        beta = 0.5_dbl * (bb-bbprime)  ! beta
        gamm = 0.5_dbl * (cc-ccprime)  ! gamma

        !!!!!!!!!!!!!!!!!!!!!!!!!!!

        n1 = cross(bb,bbprime)               ! unit vector n1
        n1mag = sqrt(sum(n1**2))
        if (n1mag<0.01_dbl) then
           return
        endif
        n1 = n1/n1mag

        n2 = cross(cc,ccprime)               ! unit vector n2
        n2mag = sqrt(sum(n2**2))
        if (n2mag<0.01_dbl) then
           return
        endif
        n2 = n2/n2mag

        dot1 = dot_product(n1,n2)            ! cos(phi)
        if (dot1<0.258819_dbl) then          ! |phi| > 75 deg
           return
        endif

        !!!!!!!!!!!!!!!!!!!!!!!!!!!

        dot2 = dot_product(bbbb,cccc) / (sqrt(sum(bbbb**2))*sqrt(sum(cccc**2)))
        if (dot2<0.258819_dbl) then          ! |psi| > 75 deg
           return
        endif

        !!!!!!!!!!!!!!!!!!!!!!!!!!!

        dot3 = dot_product(beta,aa) / (sqrt(sum(beta**2))*distance)
        if (dot3<0.0_dbl) then               ! |theta_1| > 90 deg
           return
        endif

        dot4 = dot_product(gamm,aa) / (sqrt(sum(gamm**2))*distance)
        if (dot4<0.0_dbl) then               ! |theta_2| > 90 deg
           return
        endif

        !!!!!!!!!!!!!!!!!!!!!!!!!!!
        
        juxt=1
        end subroutine check_juxt_reco

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        subroutine check_ev(r,movetype,ierr)
        implicit none
        integer, intent(in) :: movetype
        real(dbl), intent(in) :: r(3,nseg)
        integer, intent(out) :: ierr
        integer :: i, j
        real(dbl) :: p1(3), p2(3), p3(3), p4(3)
        real(dbl) :: m1(3), m2(3), l1, l2, dist, cutoff
        ierr=0
        !
        !!!!!    !!!!!
        !
        !do i=1,nseg-2  ! check segments i, j for ev  
        !   do j=i+2,nseg
        !   if (i.eq.1.and.j.eq.nseg) cycle 
        do i=1,nseg-3    ! check segments i, j for ev  
           do j=i+3,nseg
           if (i.eq.1.and.j.eq.nseg) cycle    
           if (i.eq.1.and.j.eq.nseg-1) cycle   ! 
           if (i.eq.2.and.j.eq.nseg) cycle     ! 
           !
           !do i=3,nseg-4  ! check segments i, j for ev          ! no EV for hairpin G-segment
           !  do j=i+2,nseg-2                                    ! no EV for hairpin G-segment
            !if (movetype.eq.1) then ! crankshaft move
            !  if (i.lt.pta.and.i.ge.ptb) cycle ! i not in [pta,ptb] 
            !  if (j.ge.pta.and.j.lt.ptb) cycle ! j in [pta,ptb]
            !endif
            !if (movetype.eq.2) then ! stretching move
            !  if (i.lt.pta.and.i.ge.ptb) cycle ! i not in [pta,ptb]
            !  if (j.ge.pta+1.and.j.lt.ptb-1) cycle ! j in [pta+1,ptb-1]
            !endif
            p1=r(:,i)
            p2=r(:,i+1)
            p3=r(:,j)
            if (j.eq.nseg) then
              p4=r(:,1)
            else
              p4=r(:,j+1)
            endif
            m1 = 0.5_dbl*(p1+p2)  ! midpoint of segment 1
            m2 = 0.5_dbl*(p3+p4)  ! midpoint of segment 2
            l1 = sqrt(sum((p2-p1)**2))    ! length of segment 1
            l2 = sqrt(sum((p4-p3)**2))    ! length of segment 2
            dist = sqrt(sum((m2-m1)**2))  ! distance between midpoints
            cutoff = 0.5_dbl*(l1+l2) + dia
            if (dist.gt.cutoff) cycle     ! segments cannot overlap 
            if (segdist(p1,p2,p3,p4).lt.dia) then
              ierr=1 ! Segments overlap
              return
            endif
          enddo
        enddo
        end subroutine check_ev

!------------------------------------------------------------------------------
        
        subroutine check_homf(ierr)
        implicit none
        integer, intent(out) :: ierr
        character(len=len_gauss_max) :: gcode_red
        integer :: nx_red, glen_red

        ierr=0
        call find_crossings(nseg,rtrial,nx_trial,xdat_trial)
        call gauss_code(nx_trial,xdat_trial(:,1:nx_trial),glen_trial,gcode_trial)
        if (gcode_trial(1:glen_trial).ne.gcode(1:glen)) then   ! if gauss code is unchanged then so is knot-type
           if (nx_trial.lt.15) then    ! calculate homfly of trial configuration
              call homfly(glen_trial,gcode_trial(1:glen_trial),hlen_trial,homf_trial,firsthomfcall)
           else                        ! attempt to reduce number of crossings
              call reduce_crossings(nseg,rtrial,nx_red,xdat_red)               !  reduce_crossings may cause 
              call gauss_code(nx_red,xdat_red(:,1:nx_red),glen_red,gcode_red)  ! incorrect result of homfly
              call homfly(glen_red,gcode_red(1:glen_red),hlen_trial,homf_trial,firsthomfcall)
           endif
           if (firsthomfcall) then
              firsthomfcall=.false.
           endif
           if (homf_trial(1:hlen_trial).ne.homf(1:hlen)) then
              ierr=1
           endif
        endif
        end subroutine check_homf

!------------------------------------------------------------------------------
        end program monte        
