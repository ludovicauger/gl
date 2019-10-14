PROGRAM TEST_CORRECTION
  !  #[ Documentation
  !
  ! This program estimates the wind velocity according to the values
  ! of pressures Pmod, temperatures Tmod, measured Rayleigh channel
  ! responses RRmes, and scattering ratios rho.
  !
  ! Three tables are required in input:
  ! binary file 'CALIB_GRID.dat'
  ! binary file 'TENTI_SPECTRUM.dat'
  ! ASCII file 'TransFPinterp.dat'
  !
  ! SUBROUTINES CALLED: 1
  ! subroutine correction
  !
  ! History
  !     13-Jun-2005 Paul Poli, METEO FRANCE   Original code
  !     28-Sep-2005 Paul Poli  Added dwind/dT, dwind/dP
  !     04-Nov-2005 J. de Kloe simplified by adding all subroutines together
  !                            in a single module named TentiSpectrum
  !     23-Dec-2005 D. Tan     Add dwind/dR
  !     16-Jan-2008 J. de Kloe phase out integer kind i_
  !     23-Oct-2008 J. de Kloe fix to let it run with the updated
  !                            correction subroutine.
  !     28-Sep-2009 D. Tan     Reference pulse processing
  !     14-Nov-2012 J. de Kloe remove unused use imports
  !     27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !     10-Apr-2014 M. Rennie  df/dR_int_ref included
  !     06-Feb-2015 M. Rennie  Test with freq_to_wind_fac
  !     11-Jan-2016 M. Rennie  Adapt to AUX_RBC v3.2
  !     30-Sep-2016 M. Rennie  Allow control of RB Mie correction via AUX_PAR
  !
  !  #]
  !  #[ modules used
  USE Numerics,      only: r8_ !,missing_indicator_real_r8
  USE ErrorHandler,  only: no_error, error_allocate
  USE Logging, only: program_abort
  USE TentiSpectrum, only: READ_TENTISPECTRUM, READ_TRANS, READ_GRID, &
                           CORRECTION
  USE RBC_DataStructure, only: RBC_DataType, Init_RBC_DataStructure, &
                               Init_RBC_DS, Delete_RBC_DataStructure
  USE FixedHeader,  only: systemstr_LOCAL_MET_INST, &
                          maxlen_file_class, maxlen_system
  USE MainProductHeader, only: maxlen_proc_stage, maxlen_proc_center
  USE EE_CFI_Datatypes, only: IntAs, IntAus, IntAl, IntAul, IntAd, &
                              FAdoxy,  maxlen_DateTime_KVT, &
                              DateTimeType, Construct_KVT_DateTime, &
                              IncrementDateTime, SetDateTime, &
                              PrintDateTime
  USE WriteRBCdata, only: Fill_RBC_Headers
  USE AeolusConstants, only: lambda
  !  #]
  !  #[ variables
  implicit none

  ! variables needed to load up the tables
  character(len=100) :: filename_transi,filename_spec,filename_grid
  integer            :: nfreq,nP,nT,nfr,nRR,nfd
  integer            :: iP,iT,ifr,iRR,ifd,ifreq
  real(r8_), dimension(:), allocatable     :: freq,TA,TB, &
                                              Pgrid,Tgrid,freqtmp, &
                                              RR0,fd, Fint_R
  real(r8_), dimension(:,:,:), allocatable :: spec,Fcalib, &
                                              Na_F,Nb_F
  ! variables needed to test the subroutine correction
  real(r8_), allocatable, dimension(:)     :: RR_RefPulse,corr0_RefPulse
  real(r8_), allocatable, dimension(:)     :: Pmod,Tmod,RRmes,rho,freq_to_wind_fac,&
                                              corr0,corr0dR,corr0dR_RefPulse,corr0dT,&
                                              corr0dP,corr0drho
  integer            :: i,n
  integer(IntAs)     :: Num_P, Num_T, Num_RR, Num_F, Num_FP, Num_fd
  integer            :: error_flag,AllocStatus
  TYPE(RBC_DataType) :: RBC

  ! used to fill the FH
  character(len=maxlen_file_class) :: file_class
  TYPE(DateTimeType)               :: validity_start_datetime
  TYPE(DateTimeType)               :: validity_stop_datetime
  real(r8_)                        :: validity_period 
  integer                          :: file_version
  character(len=maxlen_system)     :: system
  ! used to fill the MPH
  character(len=maxlen_proc_stage)  :: proc_stage
  character(len=maxlen_proc_center) :: proc_center
  logical                           :: product_err
  ! used to fill the SPH
  real(r8_)        :: P_min  ! in [Pa]
  real(r8_)        :: P_max  ! in [Pa]
  real(r8_)        :: T_min  ! in [K]
  real(r8_)        :: T_max  ! in [K]
  !
  real(FAdoxy)     :: FSR    ! in [GHz]
  integer(IntAus)  :: USR    ! in [MHz]
  integer(IntAus)  :: df     ! in [MHz]
  logical          :: do_Mie_corr
  real(FAdoxy)     :: Laser_Freq_Offset_Start
  real(FAdoxy)     :: Laser_Freq_Offset_Stop
  integer(IntAl)   :: Total_Num_of_Observations
  integer(IntAl)   :: Total_Num_of_Measurements
  integer(IntAl)   :: Total_Num_of_Reference_Pulses
  integer(IntAl)   :: Total_Num_of_Corrupt_Mie_Meas
  integer(IntAl)   :: Total_Num_of_Corrupt_Ray_Meas
  integer(IntAl)   :: Total_Num_of_Corrupt_Mie_RefP
  integer(IntAl)   :: Total_Num_of_Corrupt_Ray_RefP
  real(FAdoxy)     :: Average_Error_FP_Response_A
  real(FAdoxy)     :: Average_Error_FP_Response_B
  character(len=maxlen_DateTime_KVT) :: DateTimeString

  !  #]
  !  #[ main program
  error_flag = no_error

  ! load up tables
  filename_transi=''
  filename_transi='TransFPinterp.dat'
  call read_trans(nfreq,.true.,error_flag,filename=filename_transi)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"read_trans")
  allocate (freq(nfreq),TA(nfreq),TB(nfreq),STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_correction")
  call read_trans(nfreq,.false.,error_flag,&
                  TA,TB,f=freq,filename=filename_transi)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"read_trans")
  print *,'Test_correction: loaded TransFPinterp.dat'
  
  filename_spec=''
  filename_spec='TENTI_SPECTRUM.dat'
  call read_TentiSpectrum(nP,nT,nfr,.true.,error_flag,filename=filename_spec)
  if (error_flag .ne. no_error) &
        call program_abort(error_flag,"read_TentiSpectrum")
  allocate(Pgrid(nP),Tgrid(nT),freqtmp(nfr),spec(nP,nT,nfr),STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_correction")
  call read_TentiSpectrum(nP,nT,nfr,.false., error_flag,&
                          Pgrid=Pgrid,Tgrid=Tgrid,freqtmp=freqtmp,spec=spec, &
                          filename=filename_spec)
  if (error_flag .ne. no_error) &
        call program_abort(error_flag,"read_TentiSpectrum")
  print *,'Test_correction: loaded TENTI_SPECTRUM.dat'

  filename_grid=''
  filename_grid='CALIB_GRID.dat'
  call read_grid(nP,nT,nRR,nfd,nfreq,.true.,error_flag,&
                 filename=filename_grid)
  if (error_flag .ne. no_error) &
        call program_abort(error_flag,"read_grid")
  allocate (RR0(nRR),fd(nfd),Fcalib(nP,nT,nRR),&
            Fint_R(nRR),Na_F(nP,nT,nfd),Nb_F(nP,nT,nfd),STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_correction")
  call read_grid(nP,nT,nRR,nfd,nfreq,.false., error_flag,&
                 Pgrid=Pgrid,Tgrid=Tgrid,RR0=RR0,fd=fd,&
                 freq=freq,Fcalib=Fcalib, &
                 Na_F=Na_F, Nb_F=Nb_F, Fint_R=Fint_R,&
                 filename=filename_grid)
  if (error_flag .ne. no_error) &
        call program_abort(error_flag,"read_grid")
  print *,'Test_correction: loaded CALIB_GRID.dat'

  ! setup input profiles

  n=3
  allocate(RR_RefPulse(n),&
           Pmod(n),Tmod(n),RRmes(n),rho(n),freq_to_wind_fac(n),&
           corr0_RefPulse(n),&
           corr0(n),corr0dR(n),corr0dR_RefPulse(n),corr0dT(n),&
           corr0dP(n),corr0drho(n),STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_correction")

  RR_RefPulse=(/-0.2_r8_,0._r8_,0.3_r8_/)
  Pmod=(/10._r8_,510._r8_,1010._r8_/)
  Tmod=(/200._r8_,250._r8_,300._r8_/)
  RRmes=(/-0.3_r8_,0._r8_,0.4_r8_/)
  rho=(/10._r8_,10._r8_,10._r8_/)
  freq_to_wind_fac(:)=-0.5_r8_*lambda

  print *,'Test_correction: ',n,' points in input for function correction'
  print *,"REALACC(6)"
  print *,' Pmod Tmod   RRmes  rho    RR_RefPulse'
  do i=1,n
    print '(F6.1,1X,F5.1,1X,F6.3,1X,F7.3,1X,F8.3)',Pmod(i),Tmod(i),RRmes(i),&
                                                   rho(i),RR_RefPulse(i)
  enddo
  print *,"ENDREALACC"

  ! copy the data needed by the correction routine
  ! into the RBC datastructure
  call Init_RBC_DataStructure(RBC, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_RBC_DataStructure")
  
  ! specify the dimensions of the look-up table
  Num_P  = int(nP,IntAs)
  Num_T  = int(nT,IntAs)
  Num_F  = int(nfr,IntAs)
  Num_FP = int(nfreq,IntAs)
  Num_fd = int(nfd,IntAs)
  Num_RR = int(nRR,IntAs)

  !print *,"Num_P, Num_T, Num_F, Num_FP, Num_fd, Num_RR = ",&
  !         Num_P, Num_T, Num_F, Num_FP, Num_fd, Num_RR

  ! allocate and initialise the whole structure
  allocate(RBC%RBC_DS,STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_correction")

  call Init_RBC_DS(RBC%RBC_DS, Num_P, Num_T, Num_F, Num_FP, Num_fd, Num_RR, &
                   error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_RBC_DS")

  DO ifreq=1,Num_FP
     RBC%RBC_DS%TA_FP(ifreq)=TA(ifreq)
     RBC%RBC_DS%TB_FP(ifreq)=TB(ifreq)
     RBC%RBC_DS%F_FP (ifreq)=INT(freq(ifreq),IntAd)
  ENDDO

  DO iP=1,Num_P
     RBC%RBC_DS%P_Grid(iP)=INT(Pgrid(iP)*1.e2,IntAul)
  ENDDO

  DO iT=1,Num_T
     RBC%RBC_DS%T_Grid(iT)=INT(Tgrid(iT)*1.e2,IntAus)
  END DO

  DO ifr=1,Num_F
     RBC%RBC_DS%F_Gridtmp(ifr)=INT(freqtmp(ifr),IntAd)
  ENDDO

  DO ip=1,Num_P
     DO iT=1,Num_T
        DO ifr=1,Num_F
           RBC%RBC_DS%Spec_Grid_PTF(iP)%Spec_Grid_TF(iT)%Spec_Grid_F(ifr) = &
                spec(iP,iT,ifr)
        ENDDO
     ENDDO
  ENDDO

  DO iRR=1,Num_RR
     RBC%RBC_DS%RR(iRR)=RR0(iRR)
     RBC%RBC_DS%Fint_R(iRR)=INT(Fint_R(iRR),IntAd)
  ENDDO

  DO ifd=1,Num_fd
     RBC%RBC_DS%fd(ifd)=INT(fd(ifd),IntAd)
  ENDDO

  DO ip=1,Num_P
     DO iT=1,Num_T
        DO iRR=1,Num_RR
           RBC%RBC_DS%Fcalib_PTR(iP)%Fcalib_TR(iT)%Fcalib_R(iRR) = &
                Fcalib(iP,iT,iRR)
        ENDDO
        DO ifd=1,Num_fd
           RBC%RBC_DS%Nab_PTFd(iP)%Nab_TFd(iT)%Na_Fd(ifd)= &
                INT(Na_F(iP,iT,ifd),IntAul)
           RBC%RBC_DS%Nab_PTFd(iP)%Nab_TFd(iT)%Nb_Fd(ifd)= &
                INT(Nb_F(iP,iT,ifd),IntAul)
        ENDDO
     ENDDO
  ENDDO
  
  ! set some test values for FH input
  file_class = "TEST"
  file_version = 1
  system = systemstr_LOCAL_MET_INST
  call SetDateTime(validity_start_datetime,1970,01,02,12,34,56.0_r8_)
  validity_period = 1.0_r8_*365*24*60*60 - 0.001_r8_ ! 1 year in seconds
  ! NOTE: subtract 1 millisecond to make sure the ceil() rounds
  ! in the intended way. The ceil() used to get
  ! FH%Validity_Period%Validity_Stop might return with 1 second more
  ! due to machine inaccuracy ! (And this makes the result not portable!)

  validity_stop_datetime = validity_start_datetime
  call IncrementDateTime(validity_stop_datetime,validity_period)

  ! set some test values for MPH input
  ! proc_stage might be: N (near-real-time), R (reprocessing) or T (test)
  proc_stage  = "T"     ! indicating this is a only testfile
  proc_center = system(1:maxlen_Proc_Center)
                        ! the location where this file was produced
                        ! Copy (possibly truncated) of FixedHeader system
  product_err = .false. ! no errors in this test product

  ! set some test values for SPH input
  P_min          = minval(REAL(RBC%RBC_DS%P_Grid)) ! in [Pa]
  P_max          = maxval(REAL(RBC%RBC_DS%P_Grid)) ! in [Pa]
  T_min          = minval(REAL(RBC%RBC_DS%T_Grid)*1.e-2_r8_) ! in [K]
  T_max          = maxval(REAL(RBC%RBC_DS%T_Grid)*1.e-2_r8_) ! in [K]
  !
  Laser_Freq_Offset_Start       = minval(REAL(RBC%RBC_DS%F_FP,FAdoxy))*1.e-6 ! in [Mhz]
  Laser_Freq_Offset_Stop        = maxval(REAL(RBC%RBC_DS%F_FP,FAdoxy))*1.e-6 ! in [Mhz]
  Total_Num_of_Observations     = 0
  Total_Num_of_Measurements     = 0
  Total_Num_of_Reference_Pulses = 0
  Total_Num_of_Corrupt_Mie_Meas = 0
  Total_Num_of_Corrupt_Ray_Meas = 0
  Total_Num_of_Corrupt_Mie_RefP = 0
  Total_Num_of_Corrupt_Ray_RefP = 0
  Average_Error_FP_Response_A   = 0.
  Average_Error_FP_Response_B   = 0.

  ! Fill some more values
  FSR = 10.938 ! [GHz]
  USR = 1594   ! [MHz]
  df  = 25     ! [MHz]

  do_Mie_corr = .true.  ! switch on the Mie correction

  ! some test prints
  call PrintDateTime(validity_start_datetime)
  DateTimeString = Construct_KVT_DateTime(validity_start_datetime)
  print *,"validity_start_datetime:KVT formatted = "//trim(DateTimeString)
       
  call Fill_RBC_Headers(RBC, &
       file_class, &                                      ! FH inputs
       validity_start_datetime, validity_stop_datetime, & ! FH inputs
       file_version, system, &                            ! FH inputs
       proc_stage, proc_center, product_err, &            ! MPH inputs
       Num_P, Num_T, Num_F, Num_FP, Num_fd, Num_RR, &     ! SPH inputs
       P_min, P_max, T_min, T_max, &                      ! SPH inputs
       FSR, USR, df, &                                    ! SPH inputs
       Laser_Freq_Offset_Start, Laser_Freq_Offset_Stop,&  ! Ditto
       Total_Num_of_Observations,&
       Total_Num_of_Measurements,&
       Total_Num_of_Reference_Pulses,&
       Total_Num_of_Corrupt_Mie_Meas, Total_Num_of_Corrupt_Ray_Meas,&
       Total_Num_of_Corrupt_Mie_RefP, Total_Num_of_Corrupt_Ray_RefP,&
       Average_Error_FP_Response_A,   Average_Error_FP_Response_B,&
       error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Fill_RBC_Headers()")

 
  ! call the subroutine correction
  call correction &
  (RBC,&
!  nfreq,nP,nT,nfr,nRR,nfd,freq,TA,TB,Pgrid,Tgrid,freqtmp,RR0,fd,spec,Fcalib, &
   n, &
   RR_RefPulse, &
   Pmod,Tmod,RRmes,rho, freq_to_wind_fac, do_Mie_corr,&
   corr0_RefPulse, &
   corr0,corr0dR,corr0dR_RefPulse,corr0dT,corr0dP,corr0drho,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"correction")

  print *,"REALACC(6)"
  print *,"corr0_RefPulse(1:3)  =",corr0_RefPulse(1:3)
  print *,"corr0(1:3)  =",corr0(1:3)
  print *,"corr0dR(1:3)=",corr0dR(1:3)
  print *,"corr0dR_RefPulse(1:3)=",corr0dR_RefPulse(1:3)
  print *,"corr0dT(1:3)=",corr0dT(1:3)
  print *,"corr0dP(1:3)=",corr0dP(1:3)
  print *,"corr0drho(1:3)=",corr0drho(1:3)
  print *,"ENDREALACC"

  ! free up memory
  deallocate(freq,TA,TB,Pgrid,Tgrid,freqtmp,spec,RR0,fd,Fcalib)
  deallocate(Pmod,Tmod,RRmes,rho,corr0,corr0dR,corr0dR_RefPulse,corr0dT,corr0dP,corr0drho)
  deallocate(RR_RefPulse,corr0_RefPulse)
  call Delete_RBC_DataStructure(RBC)
  !  #]
END PROGRAM TEST_CORRECTION

