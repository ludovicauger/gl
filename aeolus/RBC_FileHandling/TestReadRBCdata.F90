program TestReadRBCdata
  !  #[ Documentation
  !
  ! a test program for the ReadRBCdata module
  ! written by: J. de Kloe (KNMI), 16-Feb-2006
  !
  ! Modifications:
  !     12-May-2006 D. Tan       Null use of ParKind1 module
  !     16-Jan-2008 J. de Kloe   phase out integer kind i_
  !     12-Mar-2008 J. de Kloe   adapted to changed interface of DirectBinaryIO
  !     06-Jul-2011 J. de Kloe   phase out verbosity module
  !     27-Nov-2013 M. Rennie    Include debugging output option
  !     15-Jan-2014 J. de Kloe   remove some illegal return statements
  !     27-Feb-2015 J. de Kloe   add an error check
  !     06-Aug-2015 M. Rennie    A bit more output for debugging
  !     18-Jan-2016 M. Rennie    A bit more output for debugging
  !  
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE RBC_DataStructure, only: RBC_DataType, Init_RBC_DataStructure, &
                               Delete_RBC_DataStructure, &
                               Check_RBC_DS_with_Dummy_data
  USE ReadRBCdata, only: ReadRBCfile, InitReadRBCfileModule
  USE ErrorHandler, only: no_error, error_cmdline_options
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE Logging, only: Init_Logging, program_abort
  USE EE_CFI_Datatypes, only: GetIntAs, maxlen_IntAs, IntAs
  !  #]
  !  #[ variables
  implicit none

  integer            :: error_flag, nr_of_arguments
  character(len=256) :: filename ! without extension
  character(len=256) :: argument
  TYPE(RBC_DataType) :: RBC
  logical            :: check_dummy_content

  ! a debug switch
  logical, parameter :: debug = .false.
  integer :: nfreq,nP,nT,nfr,nRR,nfd,j,k,l
  character(len=maxlen_IntAs) :: str_IntAs
  integer(IntAs)              :: value_IntAs

  !  #]
  !  #[ program code
  error_flag = no_error
  check_dummy_content = .false.

  call Init_Logging("DEBUG","NOOP",error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")  

  call Init_RBC_DataStructure(RBC, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_RBC_DataStructure")  

  !call InitReadRBCfileModule(error_flag)
  call InitReadRBCfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadRBCfileModule")

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF ( (nr_of_arguments .lt. 1) .or. (nr_of_arguments .gt. 2) ) THEN
     print *,"Usage: TestReadRBCdata <filename[without extension]>"
     print *,"Or:    TestReadRBCdata <filename[without extension]> "//&
          "-checkdummycontent"
     call program_abort(error_cmdline_options,"TestReadRBCdata")
  END IF

  call getarg_aeolus(1,filename)

  IF (nr_of_arguments .eq. 2) THEN
     call getarg_aeolus(2,argument)
     if (trim(argument) .eq. "-checkdummycontent") then
        check_dummy_content = .true.
     else
        print *,"Optional 2nd argument not recognised: "//trim(argument)
        print *,"Currently only the -checkdummycontent option "//&
             "has been implemented"
        call program_abort(error_cmdline_options,"TestReadRBCdata")
     end if
  END IF

  ! read all datablocks
  call ReadRBCfile(RBC, filename, error_flag)
  !call ReadRBCfile(RBC, filename, error_flag, Only_DBL=.true.)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadRBCfile")

  IF (debug) THEN

    str_IntAs = RBC%SPH%Num_P
    call GetIntAs(str_IntAs,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) stop 1
    nP=INT(value_IntAs)
    str_IntAs = RBC%SPH%Num_T
    call GetIntAs(str_IntAs,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) stop 1
    nT=INT(value_IntAs)
    str_IntAs = RBC%SPH%Num_F
    call GetIntAs(str_IntAs,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) stop 1
    nfr=INT(value_IntAs)
    str_IntAs = RBC%SPH%Num_FP
    call GetIntAs(str_IntAs,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) stop 1
    nfreq=INT(value_IntAs)
    str_IntAs = RBC%SPH%Num_RR
    call GetIntAs(str_IntAs,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) stop 1
    nRR=INT(value_IntAs)
    str_IntAs = RBC%SPH%Num_fd
    call GetIntAs(str_IntAs,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) stop 1
    nfd=INT(value_IntAs)

    print *, 'RBC%SPH%Num_P',nP
    print *, 'RBC%SPH%Num_T', nT
    print *, 'RBC%SPH%Num_F', nfr
    print *, 'RBC%SPH%Num_FP', nfreq
    print *, 'RBC%SPH%Num_RR',nRR
    print *, 'RBC%SPH%Num_fd',nfd
 
    DO j=1,nT 
      IF (j .EQ. 1) THEN
        print *,'Tgrid=[',RBC%RBC_DS%T_Grid(j)/100,', $'
      ELSE IF (j .EQ. nT) THEN
        print *,RBC%RBC_DS%T_Grid(j)/100,']'
      ELSE
        print *,RBC%RBC_DS%T_Grid(j)/100,', $'  ! need Temperatures in K
      END IF
    END DO

    DO j=1,nP
      IF (j .EQ. 1) THEN
        print *,'Pgrid=[',RBC%RBC_DS%P_Grid(j)/100,', $'
      ELSE IF (j .EQ. nP) THEN
        print *,RBC%RBC_DS%P_Grid(j)/100,']'
      ELSE
        print *,RBC%RBC_DS%P_Grid(j)/100,', $'  ! need Pressures in hPa
      END IF
    END DO

    DO j=1,nRR
      IF (j .EQ. 1) THEN
        print *,'RR0=[',RBC%RBC_DS%RR(j),', $'
      ELSE IF (j .EQ. nRR) THEN
        print *,RBC%RBC_DS%RR(j),']'
      ELSE
        print *,RBC%RBC_DS%RR(j),', $'  ! between -0.5 and +0.5 (approx.)
      END IF
    END DO

    DO j=1,nfreq
      IF (j .EQ. 1) THEN
        print *,'TA=[',RBC%RBC_DS%TA_FP(j),', $'
      ELSE IF (j .EQ. nfreq) THEN
        print *,RBC%RBC_DS%TA_FP(j),']'
      ELSE
        print *,RBC%RBC_DS%TA_FP(j),', $'  ! LSB counts
      END IF
    END DO

    DO j=1,nfreq
      IF (j .EQ. 1) THEN
        print *,'TB=[',RBC%RBC_DS%TB_FP(j),', $'
      ELSE IF (j .EQ. nfreq) THEN
        print *,RBC%RBC_DS%TB_FP(j),']'
      ELSE
        print *,RBC%RBC_DS%TB_FP(j),', $'  ! LSB counts
      END IF
    END DO

    DO j=1,nfreq
      IF (j .EQ. 1) THEN
        print *,'freq=[',RBC%RBC_DS%F_FP(j),', $'
      ELSE IF (j .EQ. nfreq) THEN
        print *,RBC%RBC_DS%F_FP(j),']'
      ELSE
        print *,RBC%RBC_DS%F_FP(j),', $'  ! in Hz
      END IF
    END DO

    DO j=1,nfd
      IF (j .EQ. 1) THEN
        print *,'fd=[',RBC%RBC_DS%Fd(j),', $'
      ELSE IF (j .EQ. nfd) THEN
        print *,RBC%RBC_DS%Fd(j),']'
      ELSE
        print *,RBC%RBC_DS%Fd(j),', $'  ! in Hz
      END IF
    END DO

    DO j=1,nfr
      IF (j .EQ. 1) THEN
        print *,'F_Gridtmp=[',RBC%RBC_DS%F_Gridtmp(j),', $'
      ELSE IF (j .EQ. nfr) THEN
        print *,RBC%RBC_DS%F_Gridtmp(j),']'
      ELSE
        print *,RBC%RBC_DS%F_Gridtmp(j),', $'  ! in Hz
      END IF
    END DO
    
    !DO j=1,nRR
    !   IF (j .EQ. 1) THEN
    !      print *,'example_FcalibR=[',RBC%RBC_DS%Fcalib_PTR(1)%Fcalib_TR(1)%Fcalib_R(j),', $'
    !   ELSE IF (j .EQ. nRR) THEN
    !      print *,RBC%RBC_DS%Fcalib_PTR(1)%Fcalib_TR(1)%Fcalib_R(j),']'
    !   ELSE
    !      print *,RBC%RBC_DS%Fcalib_PTR(1)%Fcalib_TR(1)%Fcalib_R(j),', $'
    !   END IF
    !END DO
    
    print *, 'nP=',nP
    print *, 'nT=',nT
    print *, 'nRR=',nRR
    print *, 'FcalibR=DBLARR(nP, nT,nRR)'

    DO k=1,nT
      DO l=1,nP
        DO j=1,nRR
          IF (j .EQ. 1) THEN
            print *,'FcalibR[',l-1,',',k-1,',0:nRR-1]=[',RBC%RBC_DS%Fcalib_PTR(l)%Fcalib_TR(k)%Fcalib_R(j),', $'
          ELSE IF (j .EQ. nRR) THEN
            print *,RBC%RBC_DS%Fcalib_PTR(l)%Fcalib_TR(k)%Fcalib_R(j),']'
          ELSE
            print *,RBC%RBC_DS%Fcalib_PTR(l)%Fcalib_TR(k)%Fcalib_R(j),', $'
          END IF
        END DO
      END DO
    END DO

    DO j=1,nRR
      IF (j .EQ. 1) THEN
        print *,'Fint_R=[',RBC%RBC_DS%Fint_R(j),', $'
      ELSE IF (j .EQ. nRR) THEN
        print *,RBC%RBC_DS%Fint_R(j),']'
      ELSE
        print *,RBC%RBC_DS%Fint_R(j),', $'  
      END IF
    END DO 
 
  END IF

  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadRBCfile")

  if (check_dummy_content) then
     print *,"Checking datacontents of dummy RBC_DS"
     call Check_RBC_DS_with_Dummy_data(RBC%RBC_DS,error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Check_RBC_DS_with_Dummy_data")
  end if

  print *,"Test succesfully completed"

  call Delete_RBC_DataStructure(RBC)
  !  #]
end program TestReadRBCdata
