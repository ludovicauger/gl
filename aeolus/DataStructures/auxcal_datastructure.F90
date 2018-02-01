module AuxCal_DataStructure
  !  #[ Description
  !     a module to define the datastructure used to store
  !     the AuxCal look-up tables,
  !     and the routines needed for initialisation, allocation
  !     and deallocation of all data structs inside it.
  !     
  !     created:    04-Jul-2011, by: J. de Kloe
  !
  !  Modifications
  !  04-Jul-2011 J. de Kloe  Initial version
  !  18-Jul-2011 J. de Kloe  make str_cntr string variable a bit larger
  !  23-Feb-2012 J. de Kloe  adapt to small interface adjustment
  !  04-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !  19-Nov-2014 J. de Kloe  case change in variables that contain 'fd'
  !
  !  #]
  !  #[ modules used
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE FixedHeader, only: FH_type, Init_FH, AsciiWrite_FH, Fill_FH_items
  USE MainProductHeader, only: MPH_type, Init_MPH, AsciiWrite_MPH, &
                               Fill_MPH_items, GetByteSize_MPH_KVT
  USE AuxCal_SPH, only: AuxCal_SPH_type, Init_AuxCal_SPH, &
                        Fill_AuxCal_SPH_items, Delete_AuxCal_SPH, &
                        AsciiWrite_AuxCal_SPH, GetByteSize_AuxCal_SPH_KVT

  ! support modules
  USE EE_CFI_Datatypes, only: DateTimeType, & !Construct_KVT_DateTime, &
       InitDateTime, SetDateTime, PrintDateTime, &
       FAdoxy, c_bytelen_fadoxy, maxlen_FAdoxy_full, SetFAdoFull_or_Missing, &
       IntAl,  IntAs, &
       IntAus, maxval_IntAus, maxlen_IntAus, SetIntAus_or_Missing, &
       c_bytelen_IntAus, &
       IntAul, maxval_IntAul, maxlen_IntAul, SetIntAul_or_Missing, &
       c_bytelen_IntAul, &
       IntAd,  maxval_IntAd,  maxlen_IntAd,  SetIntAd_or_Missing,  &
       c_bytelen_IntAd,  &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file, &
       write_IntAul_to_bin_file, read_IntAul_from_bin_file, &
       write_IntAd_to_bin_file,  read_IntAd_from_bin_file, &
       write_FAdoxy_to_bin_file, read_FAdoxy_from_bin_file, &
       BufferedFile_type,&
       read_IntAus_from_buffbin_file, missing_indicator_IntAus, &
       read_IntAul_from_buffbin_file, missing_indicator_IntAul, &
       read_IntAd_from_buffbin_file,  missing_indicator_IntAd, &
       read_FAdoxy_from_buffbin_file, missing_indicator_FAdoxy
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file, error_reading_file
  USE Compiler_Features, only: newline
  USE LunManager, only: fileunit_stdout
  !  #]
  !  #[ Parameter and data type definitions
  implicit none

  ! NOTE: the definition of this one has been moved to
  ! the AUX_CAL DPM_and_IODD document: AE-TN-MFG-L2P-CAL-004
  ! latest version is: v3.3, dated 30/06/2016
  
  ! see L2A IODD v2.4, sec. 4.2.3, table 42
  TYPE Cal_Coeff_Mie_Fd_type
     real(FAdoxy) :: C2
     real(FAdoxy) :: C3
  END TYPE Cal_Coeff_Mie_Fd_type

  ! see L2A IODD v2.4, sec. 4.2.3, table 41
  TYPE Cal_Coeff_Mie_type
     real(FAdoxy) :: K_mie
     TYPE(Cal_Coeff_Mie_Fd_type), dimension(:), pointer :: Cal_Coeff_Mie_Fd
  END TYPE Cal_Coeff_Mie_type

  ! see L2A IODD v2.4, sec. 4.2.3, table 40
  TYPE Cal_Coeff_Ray_PTFd_type
     real(FAdoxy) :: C1
     real(FAdoxy) :: C4
  END TYPE Cal_Coeff_Ray_PTFd_type

  ! see L2A IODD v2.4, sec. 4.2.3, table 39
  TYPE Cal_Coeff_Ray_PT_type
     TYPE(Cal_Coeff_Ray_PTFd_type), dimension(:), pointer :: Cal_Coeff_Ray_PTFd
  END TYPE Cal_Coeff_Ray_PT_type

  ! see L2A IODD v2.4, sec. 4.2.3, table 38
  TYPE Cal_Coeff_Ray_P_type
     TYPE(Cal_Coeff_Ray_PT_type), dimension(:), pointer :: Cal_Coeff_Ray_PT
  END TYPE Cal_Coeff_Ray_P_type

  ! see L2A IODD v2.4, sec. 4.2.3, table 37
  TYPE Cal_Coeff_Ray_type
     real(FAdoxy) :: K_ray
     TYPE(Cal_Coeff_Ray_P_type), dimension(:), pointer :: Cal_Coeff_Ray_P
  END TYPE Cal_Coeff_Ray_type

  ! see L2A IODD v2.4, sec. 4.2.3, table 36
  TYPE CAL_DS_Type
     integer(IntAul),          dimension(:), pointer :: P_Grid  ! [Pa]
     integer(IntAus),          dimension(:), pointer :: T_Grid  ! [10-2K]
     integer(IntAd),           dimension(:), pointer :: Fd_Grid ! [MHz]
     integer(IntAd),           dimension(:), pointer :: F_FP    ! [MHz]
     real(FAdoxy),             dimension(:), pointer :: TA_FP   ! no unit
     real(FAdoxy),             dimension(:), pointer :: TB_FP   ! no unit
     real(FAdoxy),             dimension(:), pointer :: Tmie_FP ! no unit
     TYPE(Cal_Coeff_Ray_type)                        :: Cal_Coeff_Ray ! struct
     TYPE(Cal_Coeff_Mie_type)                        :: Cal_Coeff_Mie ! struct
  END TYPE CAL_DS_Type

  TYPE AuxCal_DataType
     ! default headers needed for all EE_CFI type files
     TYPE(FH_type),         pointer :: FH
     TYPE(MPH_type),        pointer :: MPH
     TYPE(AuxCal_SPH_type), pointer :: SPH
     !
     ! the attached datasets
     TYPE(CAL_DS_type), pointer :: CAL_DS
  END TYPE AuxCal_DataType

  ! some often used strings
  character(len=*), parameter:: firstlast = " [printing first and last one]"
  character(len=*), parameter:: not_associated = "( : ) [seems not associated]"
  character(len=*), parameter:: not_associated2 = " [seems not associated]"

  ! debugging switch
  logical, parameter :: debug = .false.

  !  #]
  !  #[ Module interface
  !     everything is public in this module,
  !     unless explicitely given the private keyword below
  !private :: PrintSizeAndGetStep
  !  #]
contains
  !---------------------------------------------
  subroutine Init_Cal_Coeff_Mie(Cal_Coeff_Mie, Num_Fd, error_flag)
    !  #[
    TYPE(Cal_Coeff_Mie_type), intent(out) :: Cal_Coeff_Mie ! result
    integer(IntAus),          intent(in)  :: Num_Fd
    integer,                  intent(out) :: error_flag

    ! local variable
    integer :: i, AllocStatus

    error_flag = no_error

    Cal_Coeff_Mie%K_mie = missing_indicator_FAdoxy

    IF (Num_Fd .eq. 0) THEN
       ! init the struct to hold no data
       nullify(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
    ELSE
       allocate(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(1:Num_Fd),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_Cal_Coeff_Mie()"
          error_flag = error_allocate
          return
       END IF
       DO i=1,Num_Fd
          Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C2 = missing_indicator_FAdoxy
          Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C3 = missing_indicator_FAdoxy
       END DO
    END IF

  end subroutine Init_Cal_Coeff_Mie
    !  #]
  subroutine Delete_Cal_Coeff_Mie(Cal_Coeff_Mie)
    !  #[
    TYPE(Cal_Coeff_Mie_type), intent(inout) :: Cal_Coeff_Mie

    IF (associated(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)) &
         deallocate(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
    
  end subroutine Delete_Cal_Coeff_Mie
    !  #]
  subroutine Print_Cal_Coeff_Mie(Cal_Coeff_Mie,prefix,&
                                 PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Mie_type), intent(in)  :: Cal_Coeff_Mie
    character(len=*),         intent(in)  :: prefix
    logical,                  intent(in)  :: PrintAll
    integer,                  intent(out) :: error_flag
    
    call AsciiWrite_Cal_Coeff_Mie(Cal_Coeff_Mie,fileunit_stdout,prefix,&
                                  PrintAll,error_flag)

  end subroutine Print_Cal_Coeff_Mie
    !  #]
  subroutine AsciiWrite_Cal_Coeff_Mie(Cal_Coeff_Mie,fileunit,prefix,&
                                      PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Mie_type), intent(in)  :: Cal_Coeff_Mie
    integer,                  intent(in)  :: fileunit
    character(len=*),         intent(in)  :: prefix
    logical,                  intent(in)  :: PrintAll
    integer,                  intent(out) :: error_flag
    
    ! local variable
    integer            :: s, step, i
    character(len=256) :: name
    character(len=25)  :: str_cntr
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    call SetFAdoFull_or_Missing(Cal_Coeff_Mie%K_mie,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) trim(prefix)//"%K_mie = "//trim(str_FAdoxy)

    name = "%Cal_Coeff_Mie_Fd"
    IF (associated(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)) THEN
       ! get the size of the array
       s = size(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i

          call SetFAdoFull_or_Missing(Cal_Coeff_Mie%&
                        Cal_Coeff_Mie_Fd(i)%C2,str_FAdoxy,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//")%C2"//trim(str_FAdoxy)

          call SetFAdoFull_or_Missing(Cal_Coeff_Mie%&
                        Cal_Coeff_Mie_Fd(i)%C3,str_FAdoxy,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//")%C3"//trim(str_FAdoxy)

       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Cal_Coeff_Mie:"//&
                "could not convert the counter i to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Cal_Coeff_Mie: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Cal_Coeff_Mie
    !  #]
  function GetByteSize_Cal_Coeff_Mie(Cal_Coeff_Mie) result(c_bytesize)
    !  #[
    TYPE(Cal_Coeff_Mie_type), intent(in) :: Cal_Coeff_Mie
    integer                              :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy
    IF (associated(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)) THEN
       c_bytesize = c_bytesize + &
            int(size(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)*2,IntAl) * &
            c_bytelen_FAdoxy
    ELSE
       print *,"WARNING in GetByteSize_Cal_Coeff_Mie():"
       print *,"Cal_Coeff_Mie%Cal_Coeff_Mie_Fd [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

  end function GetByteSize_Cal_Coeff_Mie
    !  #]
  subroutine write_Cal_Coeff_Mie_to_bin_file(fileunit,Cal_Coeff_Mie,&
                                             error_flag)
    !  #[
    !integer,                  intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Mie_type), intent(in)  :: Cal_Coeff_Mie
    integer,                  intent(out) :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit,Cal_Coeff_Mie%K_mie,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the Cal_Coeff_Mie_Fd array
    s = size(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
    DO i=1,s
       call write_FAdoxy_to_bin_file(fileunit,&
            Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C2,error_flag)
       IF (error_flag .ne. no_error) return

       call write_FAdoxy_to_bin_file(fileunit,&
            Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C3,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine write_Cal_Coeff_Mie_to_bin_file
    !  #]
  subroutine read_CalCoeff_Mie_from_bin_file(fileunit,Cal_Coeff_Mie,&
                                             error_flag)
    !  #[
    !integer,                  intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Mie_type), intent(inout) :: Cal_Coeff_Mie
    integer,                  intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit,Cal_Coeff_Mie%K_mie,error_flag)
    IF (error_flag .ne. no_error) return

    ! read the Cal_Coeff_Mie_Fd array
    s = size(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
    DO i=1,s

       call read_FAdoxy_from_bin_file(fileunit,&
            Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C2,error_flag)
       IF (error_flag .ne. no_error) return

       call read_FAdoxy_from_bin_file(fileunit,&
            Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C3,error_flag)
       IF (error_flag .ne. no_error) return

    END DO

  end subroutine read_CalCoeff_Mie_from_bin_file
    !  #]
  subroutine read_CalCoeffMie_fr_buffbinfile(BufferedFile,Cal_Coeff_Mie,&
                                             error_flag)
    !  #[
    TYPE(BufferedFile_type),  pointer       :: BufferedFile
    TYPE(Cal_Coeff_Mie_type), intent(inout) :: Cal_Coeff_Mie
    integer,                  intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    call read_FAdoxy_from_buffbin_file(BufferedFile,Cal_Coeff_Mie%K_mie,&
                                       error_flag)
    IF (error_flag .ne. no_error) return

    ! read the Cal_Coeff_Mie_Fd array
    s = size(Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
    DO i=1,s

       call read_FAdoxy_from_buffbin_file(BufferedFile,&
            Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C2,error_flag)
       IF (error_flag .ne. no_error) return

       call read_FAdoxy_from_buffbin_file(BufferedFile,&
            Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C3,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine read_CalCoeffMie_fr_buffbinfile
    !  #]
  !---------------------------------------------
  subroutine Init_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT, Num_Fd, error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_PT_type), intent(out) :: Cal_Coeff_Ray_PT ! result
    integer(IntAus),             intent(in)  :: Num_Fd
    integer,                     intent(out) :: error_flag

    ! local variable
    integer :: i, AllocStatus

    error_flag = no_error

    IF (Num_Fd .eq. 0) THEN
       ! init the struct to hold no data
       nullify(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)
    ELSE
       allocate(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(1:Num_Fd),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_Cal_Coeff_Ray_PT()"
          error_flag = error_allocate
          return
       END IF
       DO i=1,Num_Fd
          Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C1 = missing_indicator_FAdoxy
          Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C4 = missing_indicator_FAdoxy
       END DO
    END IF

  end subroutine Init_Cal_Coeff_Ray_PT
    !  #]
  subroutine Delete_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT)
    !  #[
    TYPE(Cal_Coeff_Ray_PT_type), intent(inout) :: Cal_Coeff_Ray_PT

    IF (associated(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)) &
         deallocate(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)
    
  end subroutine Delete_Cal_Coeff_Ray_PT
    !  #]
  subroutine Print_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT,prefix,&
                                    PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_PT_type), intent(in)  :: Cal_Coeff_Ray_PT
    character(len=*),            intent(in)  :: prefix
    logical,                     intent(in)  :: PrintAll
    integer,                     intent(out) :: error_flag
    
    call AsciiWrite_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT,fileunit_stdout,prefix,&
                                     PrintAll,error_flag)

  end subroutine Print_Cal_Coeff_Ray_PT
    !  #]
  subroutine AsciiWrite_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT,fileunit,prefix,&
                                         PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_PT_type), intent(in)  :: Cal_Coeff_Ray_PT
    integer,                     intent(in)  :: fileunit
    character(len=*),            intent(in)  :: prefix
    logical,                     intent(in)  :: PrintAll
    integer,                     intent(out) :: error_flag
    
    ! local variable
    integer            :: s, step, i
    character(len=256) :: name
    character(len=25)  :: str_cntr
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    name = "%Cal_Coeff_Ray_PTFd"
    IF (associated(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)) THEN
       ! get the size of the array
       s = size(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i

          call SetFAdoFull_or_Missing(Cal_Coeff_Ray_PT%&
                        Cal_Coeff_Ray_PTFd(i)%C1,str_FAdoxy,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//")%C1"//trim(str_FAdoxy)

          call SetFAdoFull_or_Missing(Cal_Coeff_Ray_PT%&
                        Cal_Coeff_Ray_PTFd(i)%C4,str_FAdoxy,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//")%C4"//trim(str_FAdoxy)

       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Cal_Coeff_Ray_PT:"//&
                "could not convert the counter i to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Cal_Coeff_Ray_PT: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Cal_Coeff_Ray_PT
    !  #]
  function GetByteSize_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT) result(c_bytesize)
    !  #[
    TYPE(Cal_Coeff_Ray_PT_type), intent(in) :: Cal_Coeff_Ray_PT
    integer                                 :: c_bytesize ! result

    c_bytesize = 0
    IF (associated(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)) THEN
       c_bytesize = c_bytesize + &
            int(size(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)*2,IntAl) * &
            c_bytelen_FAdoxy
    ELSE
       print *,"WARNING in GetByteSize_Cal_Coeff_Ray_PT():"
       print *,"Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

  end function GetByteSize_Cal_Coeff_Ray_PT
    !  #]
  subroutine write_CalCoeffRay_PT_to_binfile(fileunit,Cal_Coeff_Ray_PT,&
                                              error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Ray_PT_type), intent(in)  :: Cal_Coeff_Ray_PT
    integer,                     intent(out) :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    ! write the Cal_Coeff_Ray_P array of structs
    s = size(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)
    DO i=1,s
       call write_FAdoxy_to_bin_file(fileunit,&
            Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C1,error_flag)
       IF (error_flag .ne. no_error) return

       call write_FAdoxy_to_bin_file(fileunit,&
            Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C4,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine write_CalCoeffRay_PT_to_binfile
    !  #]
  subroutine read_CalCoeff_Ray_PT_fr_binfile(fileunit,Cal_Coeff_Ray_PT,&
                                             error_flag)
    !  #[
    !integer,                     intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Ray_PT_type), intent(inout) :: Cal_Coeff_Ray_PT
    integer,                     intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    ! read the Cal_Coeff_Ray_PT array of structs
    s = size(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)
    DO i=1,s

       call read_FAdoxy_from_bin_file(fileunit,&
            Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C1,error_flag)
       IF (error_flag .ne. no_error) return

       call read_FAdoxy_from_bin_file(fileunit,&
            Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C4,error_flag)
       IF (error_flag .ne. no_error) return

    END DO

  end subroutine read_CalCoeff_Ray_PT_fr_binfile
    !  #]
    !        1234567890123456789012345678901
  subroutine read_CalCoeff_RayPT_buffbinfile(BufferedFile,Cal_Coeff_Ray_PT,&
                                             error_flag)
    !  #[
    TYPE(BufferedFile_type),     pointer       :: BufferedFile
    TYPE(Cal_Coeff_Ray_PT_type), intent(inout) :: Cal_Coeff_Ray_PT
    integer,                     intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    ! read the Cal_Coeff_Ray_PT array of structs
    s = size(Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd)
    DO i=1,s

       call read_FAdoxy_from_buffbin_file(BufferedFile,&
            Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C1,error_flag)
       IF (error_flag .ne. no_error) return

       call read_FAdoxy_from_buffbin_file(BufferedFile,&
            Cal_Coeff_Ray_PT%Cal_Coeff_Ray_PTFd(i)%C4,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine read_CalCoeff_RayPT_buffbinfile
    !  #]
  !---------------------------------------------
  subroutine Init_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P, Num_T, Num_Fd, error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_P_type), intent(out) :: Cal_Coeff_Ray_P ! result
    integer(IntAus),            intent(in)  :: Num_T, Num_Fd
    integer,                    intent(out) :: error_flag

    ! local variable
    integer :: i, AllocStatus

    error_flag = no_error

    IF (Num_T .eq. 0) THEN
       ! init the struct to hold no data
       nullify(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)
    ELSE
       allocate(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT(1:Num_T),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_Cal_Coeff_Ray_P()"
          error_flag = error_allocate
          return
       END IF
       DO i=1,Num_T
          call Init_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT(i),&
                                     Num_Fd, error_flag)
          IF (error_flag .ne. no_error) return
       END DO
    END IF

  end subroutine Init_Cal_Coeff_Ray_P
    !  #]
  subroutine Delete_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P)
    !  #[
    TYPE(Cal_Coeff_Ray_P_type), intent(inout) :: Cal_Coeff_Ray_P

    ! local variable
    integer :: i

    IF (associated(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)) THEN
       DO i=1,size(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)
          call Delete_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT(i))
       END DO
       deallocate(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)
    END IF
    
  end subroutine Delete_Cal_Coeff_Ray_P
    !  #]
  subroutine Print_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P,prefix,&
                                   PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_P_type), intent(in)  :: Cal_Coeff_Ray_P
    character(len=*),           intent(in)  :: prefix
    logical,                    intent(in)  :: PrintAll
    integer,                    intent(out) :: error_flag
    
    call AsciiWrite_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P,fileunit_stdout,prefix,&
                                    PrintAll,error_flag)

  end subroutine Print_Cal_Coeff_Ray_P
    !  #]
  subroutine AsciiWrite_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P,fileunit,prefix,&
                                        PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_P_type), intent(in)  :: Cal_Coeff_Ray_P
    integer,                    intent(in)  :: fileunit
    character(len=*),           intent(in)  :: prefix
    logical,                    intent(in)  :: PrintAll
    integer,                    intent(out) :: error_flag
    
    ! local variable
    integer            :: s, step, i
    character(len=256) :: name
    character(len=25)  :: str_cntr

    error_flag = no_error

    name = "%Cal_Coeff_Ray_PT"
    IF (associated(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)) THEN
       ! get the size of the array
       s = size(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call AsciiWrite_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT(i),&
                  fileunit, prefix=trim(prefix)//trim(name)//"("//&
                  trim(adjustl(str_cntr))//")",PrintAll=PrintAll, &
                  error_flag=error_flag)
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Cal_Coeff_Ray_P:"//&
                "could not convert the counter i to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Cal_Coeff_Ray_P: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Cal_Coeff_Ray_P
    !  #]
  function GetByteSize_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P) result(c_bytesize)
    !  #[
    TYPE(Cal_Coeff_Ray_P_type), intent(in) :: Cal_Coeff_Ray_P
    integer                                :: c_bytesize ! result

    c_bytesize = 0
    IF (associated(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)) THEN
       c_bytesize = c_bytesize + &
            int(size(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT) * &
            GetByteSize_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_P%&
                                         Cal_Coeff_Ray_PT(1)),IntAl)
    ELSE
       print *,"WARNING in GetByteSize_Cal_Coeff_Ray_P():"
       print *,"Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

  end function GetByteSize_Cal_Coeff_Ray_P
    !  #]
  subroutine write_CalCoeffRay_P_to_bin_file(fileunit,Cal_Coeff_Ray_P,&
                                               error_flag)
    !  #[
    !integer,                    intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Ray_P_type), intent(in)  :: Cal_Coeff_Ray_P
    integer,                    intent(out) :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    ! write the Cal_Coeff_Ray_P array of structs
    s = size(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)
    DO i=1,s
       call write_CalCoeffRay_PT_to_binfile(fileunit,&
                  Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine write_CalCoeffRay_P_to_bin_file
    !  #]
  subroutine read_CalCoeff_Ray_P_fr_bin_file(fileunit,Cal_Coeff_Ray_P,&
                                             error_flag)
    !  #[
    !integer,                    intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Ray_P_type), intent(inout) :: Cal_Coeff_Ray_P
    integer,                    intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    ! read the Cal_Coeff_Ray_P array of structs
    s = size(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)
    DO i=1,s
       call read_CalCoeff_Ray_PT_fr_binfile(fileunit,&
            Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine read_CalCoeff_Ray_P_fr_bin_file
    !  #]
  subroutine read_CalCoeff_Ray_P_buffbinfile(BufferedFile,Cal_Coeff_Ray_P,&
                                             error_flag)
    !  #[
    TYPE(BufferedFile_type),    pointer       :: BufferedFile
    TYPE(Cal_Coeff_Ray_P_type), intent(inout) :: Cal_Coeff_Ray_P
    integer,                    intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    ! read the Cal_Coeff_Ray_P array of structs
    s = size(Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT)
    DO i=1,s
       call read_CalCoeff_RayPT_buffbinfile(BufferedFile,&
            Cal_Coeff_Ray_P%Cal_Coeff_Ray_PT(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine read_CalCoeff_Ray_P_buffbinfile
    !  #]
  !---------------------------------------------
  subroutine Init_Cal_Coeff_Ray(Cal_Coeff_Ray, Num_P, Num_T, Num_Fd, error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_type), intent(out) :: Cal_Coeff_Ray ! result
    integer(IntAus),          intent(in)  :: Num_P, Num_T, Num_Fd
    integer,                  intent(out) :: error_flag

    ! local variable
    integer :: i, AllocStatus

    error_flag = no_error

    Cal_Coeff_Ray%K_ray = missing_indicator_FAdoxy
    IF (Num_P .eq. 0) THEN
       ! init the struct to hold no data
       nullify(Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    ELSE
       allocate(Cal_Coeff_Ray%Cal_Coeff_Ray_P(1:Num_P),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_Cal_Coeff_Ray()"
          error_flag = error_allocate
          return
       END IF
       DO i=1,Num_P
          call Init_Cal_Coeff_Ray_P(Cal_Coeff_Ray%Cal_Coeff_Ray_P(i),&
                                    Num_T, Num_Fd, error_flag)
          IF (error_flag .ne. no_error) return
       END DO
    END IF

  end subroutine Init_Cal_Coeff_Ray
    !  #]
  subroutine Delete_Cal_Coeff_Ray(Cal_Coeff_Ray)
    !  #[
    TYPE(Cal_Coeff_Ray_type), intent(inout) :: Cal_Coeff_Ray

    ! local variable
    integer :: i

    IF (associated(Cal_Coeff_Ray%Cal_Coeff_Ray_P)) THEN
       DO i=1,size(Cal_Coeff_Ray%Cal_Coeff_Ray_P)
          call Delete_Cal_Coeff_Ray_P(Cal_Coeff_Ray%Cal_Coeff_Ray_P(i))
       END DO
       deallocate(Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    END IF
    
  end subroutine Delete_Cal_Coeff_Ray
    !  #]
  subroutine Print_Cal_Coeff_Ray(Cal_Coeff_Ray,prefix,&
                                 PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_type), intent(in)  :: Cal_Coeff_Ray
    character(len=*),         intent(in)  :: prefix
    logical,                  intent(in)  :: PrintAll
    integer,                  intent(out) :: error_flag
    
    call AsciiWrite_Cal_Coeff_Ray(Cal_Coeff_Ray,fileunit_stdout,prefix,&
                                  PrintAll,error_flag)

  end subroutine Print_Cal_Coeff_Ray
    !  #]
  subroutine AsciiWrite_Cal_Coeff_Ray(Cal_Coeff_Ray,fileunit,prefix,&
                                      PrintAll,error_flag)
    !  #[
    TYPE(Cal_Coeff_Ray_type), intent(in)  :: Cal_Coeff_Ray
    integer,                  intent(in)  :: fileunit
    character(len=*),         intent(in)  :: prefix
    logical,                  intent(in)  :: PrintAll
    integer,                  intent(out) :: error_flag
    
    ! local variable
    integer            :: s, step, i
    character(len=256) :: name
    character(len=25)  :: str_cntr
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    call SetFAdoFull_or_Missing(Cal_Coeff_Ray%K_ray,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) trim(prefix)//"%K_ray = "//trim(str_FAdoxy)

    name = "%Cal_Coeff_Ray_P"
    IF (associated(Cal_Coeff_Ray%Cal_Coeff_Ray_P)) THEN
       ! get the size of the array
       s = size(Cal_Coeff_Ray%Cal_Coeff_Ray_P)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call AsciiWrite_Cal_Coeff_Ray_P(Cal_Coeff_Ray%Cal_Coeff_Ray_P(i),&
                  fileunit, prefix=trim(prefix)//trim(name)//"("//&
                  trim(adjustl(str_cntr))//")",PrintAll=PrintAll, &
                  error_flag=error_flag)
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Cal_Coeff_Ray:"//&
                "could not convert the counter i to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Cal_Coeff_Ray: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Cal_Coeff_Ray
    !  #]
  function GetByteSize_Cal_Coeff_Ray(Cal_Coeff_Ray) result(c_bytesize)
    !  #[
    TYPE(Cal_Coeff_Ray_type), intent(in) :: Cal_Coeff_Ray
    integer                              :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy
    IF (associated(Cal_Coeff_Ray%Cal_Coeff_Ray_P)) THEN
       c_bytesize = c_bytesize + &
            int(size(Cal_Coeff_Ray%Cal_Coeff_Ray_P) * &
            GetByteSize_Cal_Coeff_Ray_P(Cal_Coeff_Ray%Cal_Coeff_Ray_P(1)),IntAl)
    ELSE
       print *,"WARNING in GetByteSize_Cal_Coeff_Ray():"
       print *,"Cal_Coeff_Ray%Cal_Coeff_Ray_P [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

  end function GetByteSize_Cal_Coeff_Ray
    !  #]
  subroutine write_Cal_Coeff_Ray_to_bin_file(fileunit,Cal_Coeff_Ray,error_flag)
    !  #[
    !integer,                  intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Ray_type), intent(in)  :: Cal_Coeff_Ray
    integer,                  intent(out) :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit,Cal_Coeff_Ray%K_ray,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the Cal_Coeff_Ray array of structs
    s = size(Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    DO i=1,s
       call write_CalCoeffRay_P_to_bin_file(fileunit,&
                  Cal_Coeff_Ray%Cal_Coeff_Ray_P(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine write_Cal_Coeff_Ray_to_bin_file
    !  #]
  subroutine read_CalCoeff_Ray_from_bin_file(fileunit,Cal_Coeff_Ray,error_flag)
    !  #[
    !integer,                  intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Cal_Coeff_Ray_type), intent(inout) :: Cal_Coeff_Ray
    integer,                  intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit,Cal_Coeff_Ray%K_ray,error_flag)
    IF (error_flag .ne. no_error) return

    ! read the Cal_Coeff_Ray array of structs
    s = size(Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    DO i=1,s
       call read_CalCoeff_Ray_P_fr_bin_file(fileunit,&
            Cal_Coeff_Ray%Cal_Coeff_Ray_P(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine read_CalCoeff_Ray_from_bin_file
    !  #]
  subroutine read_CalCoeffRay_fr_buffbinfile(BufferedFile,Cal_Coeff_Ray,&
                                             error_flag)
    !  #[
    TYPE(BufferedFile_type),  pointer       :: BufferedFile
    TYPE(Cal_Coeff_Ray_type), intent(inout) :: Cal_Coeff_Ray
    integer,                  intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    call read_FAdoxy_from_buffbin_file(BufferedFile,Cal_Coeff_Ray%K_ray,&
                                       error_flag)
    IF (error_flag .ne. no_error) return

    ! read the Cal_Coeff_Ray array of structs
    s = size(Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    DO i=1,s
       call read_CalCoeff_Ray_P_buffbinfile(BufferedFile,&
            Cal_Coeff_Ray%Cal_Coeff_Ray_P(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine read_CalCoeffRay_fr_buffbinfile
    !  #]
  !---------------------------------------------
  subroutine Init_CAL_DS(CAL_DS, Num_P, Num_T, Num_Fd, Num_FP, error_flag)
    !  #[
    TYPE(CAL_DS_type), intent(out) :: CAL_DS ! result
    integer(IntAus),   intent(in)  :: Num_P, Num_T, Num_Fd, Num_FP
    integer,           intent(out) :: error_flag

    ! local variable
    integer :: AllocStatus

    error_flag = no_error

    !  #[ init the P_Grid array
    IF (Num_P .eq. 0) THEN
       ! init the struct to hold no data
       nullify(CAL_DS%P_Grid)
    ELSE
       allocate(CAL_DS%P_Grid(1:Num_P),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_CAL_DS()"
          error_flag = error_allocate
          return
       END IF
       CAL_DS%P_Grid(:) = missing_indicator_IntAul
    END IF
    !  #]
    !  #[ init the T_Grid array
    IF (Num_T .eq. 0) THEN
       ! init the struct to hold no data
       nullify(CAL_DS%T_Grid)
    ELSE
       allocate(CAL_DS%T_Grid(1:Num_T),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_CAL_DS()"
          error_flag = error_allocate
          return
       END IF
       CAL_DS%T_Grid(:) = missing_indicator_IntAus
    END IF
    !  #]
    !  #[ init the Fd_Grid array
    IF (Num_Fd .eq. 0) THEN
       ! init the struct to hold no data
       nullify(CAL_DS%Fd_Grid)
    ELSE
       allocate(CAL_DS%Fd_Grid(1:Num_Fd),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_CAL_DS()"
          error_flag = error_allocate
          return
       END IF
       CAL_DS%Fd_Grid(:) = missing_indicator_IntAd
    END IF
    !  #]
    !  #[ init the F_FP, TA_FP, TB_FP, Tmie_FParrays
    IF (Num_FP .eq. 0) THEN
       ! init the struct to hold no data
       nullify(CAL_DS%F_FP,CAL_DS%TA_FP,CAL_DS%TB_FP,CAL_DS%Tmie_FP)
    ELSE
       allocate(CAL_DS%F_FP( 1:Num_FP),&
                CAL_DS%TA_FP(1:Num_FP),&
                CAL_DS%TB_FP(1:Num_FP),&
                CAL_DS%Tmie_FP(1:Num_FP),&
                STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_CAL_DS()"
          error_flag = error_allocate
          return
       END IF
       CAL_DS%F_FP(:)    = missing_indicator_IntAd
       CAL_DS%TA_FP(:)   = missing_indicator_FAdoxy
       CAL_DS%TB_FP(:)   = missing_indicator_FAdoxy
       CAL_DS%Tmie_FP(:) = missing_indicator_FAdoxy
    END IF
    !  #]
    !  #[ init the Cal_Coeff_Ray and Cal_Coeff_Ray structs
    call Init_Cal_Coeff_Ray(CAL_DS%Cal_Coeff_Ray, Num_P, Num_T, Num_Fd, &
                            error_flag)
    IF (error_flag .ne. no_error) return
    call Init_Cal_Coeff_Mie(CAL_DS%Cal_Coeff_Mie, Num_Fd, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

  end subroutine Init_CAL_DS
    !  #]
  subroutine Delete_CAL_DS(CAL_DS)
    !  #[
    TYPE(CAL_DS_type), intent(inout) :: CAL_DS

    IF (associated(CAL_DS%P_Grid))  deallocate(CAL_DS%P_Grid)
    IF (associated(CAL_DS%T_Grid))  deallocate(CAL_DS%T_Grid)
    IF (associated(CAL_DS%Fd_Grid)) deallocate(CAL_DS%Fd_Grid)
    IF (associated(CAL_DS%F_FP))    deallocate(CAL_DS%F_FP)
    IF (associated(CAL_DS%TA_FP))   deallocate(CAL_DS%TA_FP)
    IF (associated(CAL_DS%TB_FP))   deallocate(CAL_DS%TB_FP)
    IF (associated(CAL_DS%Tmie_FP)) deallocate(CAL_DS%Tmie_FP)

    call Delete_Cal_Coeff_Ray(CAL_DS%Cal_Coeff_Ray)
    call Delete_Cal_Coeff_Mie(CAL_DS%Cal_Coeff_Mie)

  end subroutine Delete_CAL_DS
    !  #]
  subroutine Print_CAL_DS(CAL_DS,prefix,PrintAll,error_flag)
    !  #[
    ! WARNING: PrintAll=.true. will generate about 57 MB ascii output !!!
    TYPE(CAL_DS_type), intent(in)  :: CAL_DS
    character(len=*),  intent(in)  :: prefix
    logical,           intent(in)  :: PrintAll
    integer,           intent(out) :: error_flag

    call AsciiWrite_CAL_DS(CAL_DS,fileunit_stdout,prefix,PrintAll,error_flag)

  end subroutine Print_CAL_DS
    !  #]
  subroutine AsciiWrite_CAL_DS(CAL_DS,fileunit,prefix,PrintAll,error_flag)
    !  #[
    ! WARNING: PrintAll=.true. will generate about 57 MB ascii output !!!
    TYPE(CAL_DS_type), intent(in)  :: CAL_DS
    integer,           intent(in)  :: fileunit
    character(len=*),  intent(in)  :: prefix
    logical,           intent(in)  :: PrintAll
    integer,           intent(out) :: error_flag

    ! local variables
    integer                      :: s, step, i
    character(len=maxlen_IntAus) :: str_IntAus
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_IntAd)  :: str_IntAd
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=15)            :: name
    character(len=25)            :: str_cntr

    error_flag = no_error

    !  #[ P_Grid
    name = "%P_Grid"
    IF (associated(CAL_DS%P_Grid)) THEN
       ! get the size of the array
       s = size(CAL_DS%P_Grid)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call SetIntAul_or_Missing(CAL_DS%P_Grid(i),str_IntAul,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) &
               trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//") = "//trim(str_IntAul)//" [Pa]"
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF
    !  #]
    !  #[ T_Grid
    name = "%T_Grid"
    IF (associated(CAL_DS%T_Grid)) THEN
       ! get the size of the array
       s = size(CAL_DS%T_Grid)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call SetIntAus_or_Missing(CAL_DS%T_Grid(i),str_IntAus,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) &
               trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//") = "//trim(str_IntAul)//" [10-2K]"
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF
    !  #]
    !  #[ Fd_Grid
    name = "%Fd_Grid"
    IF (associated(CAL_DS%Fd_Grid)) THEN
       ! get the size of the array
       s = size(CAL_DS%Fd_Grid)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call SetIntAd_or_Missing(CAL_DS%Fd_Grid(i),str_IntAd,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) &
               trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//") = "//trim(str_IntAd)//" [Hz]"
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF
    !  #]
    !  #[ F_FP
    name = "%F_FP"
    IF (associated(CAL_DS%F_FP)) THEN
       ! get the size of the array
       s = size(CAL_DS%F_FP)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call SetIntAd_or_Missing(CAL_DS%F_FP(i),str_IntAd,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) &
               trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//") = "//trim(str_IntAd)//" [Hz]"
       END DO
    ELSE
        write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF
    !  #]
    !  #[ TA_FP
    name = "%TA_FP"
    IF (associated(CAL_DS%TA_FP)) THEN
       ! get the size of the array
       s = size(CAL_DS%TA_FP)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       write(fileunit,*,err=999) "REALACC(12)"
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call SetFAdoFull_or_missing(CAL_DS%TA_FP(i),str_FAdoxy,error_flag)
          if (error_flag .ne. no_error) return

          write(fileunit,"(a)",err=999) &
               trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//") = "//trim(str_FAdoxy)
       END DO
       write(fileunit,*,err=999) "ENDREALACC"
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF
    !  #]
    !  #[ TB_FP
    name = "%TB_FP"
    IF (associated(CAL_DS%TB_FP)) THEN
       ! get the size of the array
       s = size(CAL_DS%TB_FP)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       write(fileunit,*,err=999) "REALACC(12)"
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call SetFAdoFull_or_missing(CAL_DS%TB_FP(i),str_FAdoxy,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) &
               trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//") = "//trim(str_FAdoxy)
       END DO
       write(fileunit,*,err=999) "ENDREALACC"
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF
    !  #]
    !  #[ Tmie_FP
    name = "%Tmie_FP"
    IF (associated(CAL_DS%Tmie_FP)) THEN
       ! get the size of the array
       s = size(CAL_DS%Tmie_FP)
       IF (PrintAll) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       write(fileunit,*,err=999) "REALACC(12)"
       DO i=1,s,step
          write(str_cntr,*,err=998) i
          call SetFAdoFull_or_missing(CAL_DS%Tmie_FP(i),str_FAdoxy,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) &
               trim(prefix)//trim(name)//"("//&
               trim(adjustl(str_cntr))//") = "//trim(str_FAdoxy)
       END DO
       write(fileunit,*,err=999) "ENDREALACC"
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated)
    END IF
    !  #]

    call AsciiWrite_Cal_Coeff_Ray(CAL_DS%Cal_Coeff_Ray,fileunit,&
              prefix=trim(prefix)//"%Cal_Coeff_Ray",&
              PrintAll=PrintAll,error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Cal_Coeff_Mie(CAL_DS%Cal_Coeff_Mie,fileunit,&
              prefix=trim(prefix)//"%Cal_Coeff_Mie",&
              PrintAll=PrintAll,error_flag=error_flag)
    if (error_flag .ne. no_error) return


    return

998 call logmsg(log_error,"conversion error in AsciiWrite_CAL_DS:"//&
                "could not convert the counter i to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_CAL_DS: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_CAL_DS
    !  #]
  function GetByteSize_CAL_DS(CAL_DS) result(c_bytesize)
    !  #[
    TYPE(CAL_DS_type), intent(in) :: CAL_DS
    integer                       :: c_bytesize ! result

    c_bytesize = 0

    IF (associated(CAL_DS%P_Grid)) THEN
       c_bytesize = c_bytesize + &
                    int(size(CAL_DS%P_Grid) * c_bytelen_IntAul,IntAl)
    ELSE
       print *,"WARNING in GetByteSize_CAL_DS():"
       print *,"CAL_DS%P_Grid [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

    IF (associated(CAL_DS%T_Grid)) THEN
       c_bytesize = c_bytesize + &
                    int(size(CAL_DS%T_Grid) * c_bytelen_IntAus,IntAl)
    ELSE
       print *,"WARNING in GetByteSize_CAL_DS():"
       print *,"CAL_DS%T_Grid [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

    IF (associated(CAL_DS%Fd_Grid)) THEN
       c_bytesize = c_bytesize + &
                    int(size(CAL_DS%Fd_Grid) * c_bytelen_IntAd,IntAl)
    ELSE
       print *,"WARNING in GetByteSize_CAL_DS():"
       print *,"CAL_DS%Fd_Grid [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

    IF (associated(CAL_DS%F_FP)) THEN
       c_bytesize = c_bytesize + &
                    int(size(CAL_DS%F_FP) * c_bytelen_IntAd,IntAl)
    ELSE
       print *,"WARNING in GetByteSize_CAL_DS():"
       print *,"CAL_DS%F_FP [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

    IF (associated(CAL_DS%TA_FP)) THEN
       c_bytesize = c_bytesize + &
                    int(size(CAL_DS%TA_FP) * c_bytelen_FAdoxy,IntAl)
    ELSE
       print *,"WARNING in GetByteSize_CAL_DS():"
       print *,"CAL_DS%TA_FP [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

    IF (associated(CAL_DS%TB_FP)) THEN
       c_bytesize = c_bytesize + &
                    int(size(CAL_DS%TB_FP) * c_bytelen_FAdoxy,IntAl)
    ELSE
       print *,"WARNING in GetByteSize_CAL_DS():"
       print *,"CAL_DS%TB_FP [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

    IF (associated(CAL_DS%Tmie_FP)) THEN
       c_bytesize = c_bytesize + &
                    int(size(CAL_DS%Tmie_FP) * c_bytelen_FAdoxy,IntAl)
    ELSE
       print *,"WARNING in GetByteSize_CAL_DS():"
       print *,"CAL_DS%Tmie_FP [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

    c_bytesize = c_bytesize + &
         GetByteSize_Cal_Coeff_Ray(CAL_DS%Cal_Coeff_Ray) + &
         GetByteSize_Cal_Coeff_Mie(CAL_DS%Cal_Coeff_Mie)

  end function GetByteSize_CAL_DS
    !  #]
  subroutine Write_CAL_DS(fileunit,CAL_DS,error_flag)
    !  #[
    !integer,           intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(CAL_DS_type), intent(in)  :: CAL_DS
    integer,           intent(out) :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error

    ! write the P_Grid array
    s = size(CAL_DS%P_Grid)
    DO i=1,s
       call write_IntAul_to_bin_file(fileunit,CAL_DS%P_Grid(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the T_Grid array
    s = size(CAL_DS%T_Grid)
    DO i=1,s
       call write_IntAus_to_bin_file(fileunit,CAL_DS%T_Grid(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the Fd_Grid array
    s = size(CAL_DS%Fd_Grid)
    DO i=1,s
       call write_IntAd_to_bin_file(fileunit,CAL_DS%Fd_Grid(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the F_FP array
    s = size(CAL_DS%F_FP)
    DO i=1,s
       call write_IntAd_to_bin_file(fileunit,CAL_DS%F_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the TA_FP array
    s = size(CAL_DS%TA_FP)
    DO i=1,s
       call write_FAdoxy_to_bin_file(fileunit,CAL_DS%TA_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the TB_FP array
    s = size(CAL_DS%TB_FP)
    DO i=1,s
       call write_FAdoxy_to_bin_file(fileunit,CAL_DS%TB_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the Tmie_FP array
    s = size(CAL_DS%Tmie_FP)
    DO i=1,s
       call write_FAdoxy_to_bin_file(fileunit,CAL_DS%Tmie_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the Cal_Coeff_Ray struct
    call write_Cal_Coeff_Ray_to_bin_file(fileunit,CAL_DS%Cal_Coeff_Ray,&
                                         error_flag)
    IF (error_flag .ne. no_error) return

    ! write the Cal_Coeff_Mie struct
    call write_Cal_Coeff_Mie_to_bin_file(fileunit,CAL_DS%Cal_Coeff_Mie,&
                                         error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_CAL_DS
    !  #]
  subroutine Read_CAL_DS(fileunit,CAL_DS,error_flag)
    !  #[
    !integer,           intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(CAL_DS_type), intent(inout) :: CAL_DS
    integer,           intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error
    
    ! read the P_Grid array
    s = size(CAL_DS%P_Grid)
    DO i=1,s
       call read_IntAul_from_bin_file(fileunit,CAL_DS%P_Grid(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"P_Grid succesfully read, s=",s
       print *,"CAL_DS%P_Grid(:) = ",CAL_DS%P_Grid(:)
    END IF

    ! read the T_Grid array
    s = size(CAL_DS%T_Grid)
    DO i=1,s
       call read_IntAus_from_bin_file(fileunit,CAL_DS%T_Grid(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"T_Grid succesfully read, s=",s
       print *,"CAL_DS%T_Grid(:) = ",CAL_DS%T_Grid(:)
    END IF

    ! read the Fd_grid array
    s = size(CAL_DS%Fd_Grid)
    DO i=1,s
       call read_IntAd_from_bin_file(fileunit,CAL_DS%Fd_Grid(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"Fd_Grid succesfully read, s=",s
       print *,"CAL_DS%Fd_Grid(:) = ",CAL_DS%Fd_Grid(:)
    END IF

    ! read the F_FP array
    s = size(CAL_DS%F_FP)
    DO i=1,s
       call read_IntAd_from_bin_file(fileunit,CAL_DS%F_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"F_FP succesfully read, s=",s
       print *,"CAL_DS%F_FP(1:10) = ",CAL_DS%F_FP(1:10)
       print *,"CAL_DS%F_FP(s-9:s) = ",CAL_DS%F_FP(s-9:s)
    END IF

    ! read the TA_FP array
    s = size(CAL_DS%TA_FP)
    DO i=1,s
       call read_FAdoxy_from_bin_file(fileunit,CAL_DS%TA_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"TA_FP succesfully read, s=",s
       print *,"REALACC(12)"
       print *,"CAL_DS%TA_FP(1:10) = ",CAL_DS%TA_FP(1:10)
       print *,"CAL_DS%TA_FP(s-9:s) = ",CAL_DS%TA_FP(s-9:s)
       print *,"ENDREALACC"
    END IF

    ! read the TB_FP array
    s = size(CAL_DS%TB_FP)
    DO i=1,s
       call read_FAdoxy_from_bin_file(fileunit,CAL_DS%TB_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"TB_FP succesfully read, s=",s
       print *,"REALACC(12)"
       print *,"CAL_DS%TB_FP(1:10) = ",CAL_DS%TB_FP(1:10)
       print *,"CAL_DS%TB_FP(s-9:s) = ",CAL_DS%TB_FP(s-9:s)
       print *,"ENDREALACC"
    END IF

    ! read the Tmie_FP array
    s = size(CAL_DS%Tmie_FP)
    DO i=1,s
       call read_FAdoxy_from_bin_file(fileunit,CAL_DS%Tmie_FP(i),error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"Tmie_FP succesfully read, s=",s
       print *,"REALACC(12)"
       print *,"CAL_DS%Tmie_FP(1:10) = ",CAL_DS%Tmie_FP(1:10)
       print *,"CAL_DS%Tmie_FP(s-9:s) = ",CAL_DS%Tmie_FP(s-9:s)
       print *,"ENDREALACC"
    END IF

    ! read the Cal_Coeff_Ray struct
    call read_CalCoeff_Ray_from_bin_file(fileunit,CAL_DS%Cal_Coeff_Ray,&
                                         error_flag)
    IF (error_flag .ne. no_error) return

    ! read the Cal_Coeff_Mie struct
    call read_CalCoeff_Mie_from_bin_file(fileunit,CAL_DS%Cal_Coeff_Mie,&
                                         error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_CAL_DS
    !  #]
  subroutine Read_CAL_DS_Buff(BufferedFile,CAL_DS,error_flag)
    !  #[
    TYPE(BufferedFile_type), pointer       :: BufferedFile
    TYPE(CAL_DS_type),       intent(inout) :: CAL_DS
    integer,                 intent(out)   :: error_flag

    ! local variables
    integer :: i,s
    
    error_flag = no_error
    
    ! read the P_Grid array
    s = size(CAL_DS%P_Grid)
    DO i=1,s
       call read_IntAul_from_buffbin_file(BufferedFile,CAL_DS%P_Grid(i),&
                                          error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"P_Grid succesfully read, s=",s
       print *,"CAL_DS%P_Grid(:) = ",CAL_DS%P_Grid(:)
    END IF

    ! read the T_Grid array
    s = size(CAL_DS%T_Grid)
    DO i=1,s
       call read_IntAus_from_buffbin_file(BufferedFile,CAL_DS%T_Grid(i),&
                                          error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"T_Grid succesfully read, s=",s
       print *,"CAL_DS%T_Grid(:) = ",CAL_DS%T_Grid(:)
    END IF

    ! read the Fd_Grid array
    s = size(CAL_DS%Fd_Grid)
    DO i=1,s
       call read_IntAd_from_buffbin_file(BufferedFile,CAL_DS%Fd_Grid(i),&
                                         error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"Fd_Grid succesfully read, s=",s
       print *,"CAL_DS%Fd_Grid(:) = ",CAL_DS%Fd_Grid(:)
    END IF

    ! read the F_FP array
    s = size(CAL_DS%F_FP)
    DO i=1,s
       call read_IntAd_from_buffbin_file(BufferedFile,CAL_DS%F_FP(i),&
                                         error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"F_FP succesfully read, s=",s
       print *,"CAL_DS%F_FP(1:10) = ",CAL_DS%F_FP(1:10)
       print *,"CAL_DS%F_FP(s-9:s) = ",CAL_DS%F_FP(s-9:s)
    END IF

    ! read the TA_FP array
    s = size(CAL_DS%TA_FP)
    DO i=1,s
       call read_FAdoxy_from_buffbin_file(BufferedFile,CAL_DS%TA_FP(i),&
                                          error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"TA_FP succesfully read, s=",s
       print *,"REALACC(12)"
       print *,"CAL_DS%TA_FP(1:10) = ",CAL_DS%TA_FP(1:10)
       print *,"CAL_DS%TA_FP(s-9:s) = ",CAL_DS%TA_FP(s-9:s)
       print *,"ENDREALACC"
    END IF

    ! read the TB_FP array
    s = size(CAL_DS%TB_FP)
    DO i=1,s
       call read_FAdoxy_from_buffbin_file(BufferedFile,CAL_DS%TB_FP(i),&
                                          error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"TB_FP succesfully read, s=",s
       print *,"REALACC(12)"
       print *,"CAL_DS%TB_FP(1:10) = ",CAL_DS%TB_FP(1:10)
       print *,"CAL_DS%TB_FP(s-9:s) = ",CAL_DS%TB_FP(s-9:s)
       print *,"ENDREALACC"
    END IF

    ! read the Tmie_FP array
    s = size(CAL_DS%Tmie_FP)
    DO i=1,s
       call read_FAdoxy_from_buffbin_file(BufferedFile,CAL_DS%Tmie_FP(i),&
                                          error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    IF (debug) THEN
       print *,"Tmie_FP succesfully read, s=",s
       print *,"REALACC(12)"
       print *,"CAL_DS%Tmie_FP(1:10) = ",CAL_DS%Tmie_FP(1:10)
       print *,"CAL_DS%Tmie_FP(s-9:s) = ",CAL_DS%Tmie_FP(s-9:s)
       print *,"ENDREALACC"
    END IF

    ! read the Cal_Coeff_Ray struct
    call read_CalCoeffRay_fr_buffbinfile(BufferedFile, &
                        CAL_DS%Cal_Coeff_Ray, error_flag)
    IF (error_flag .ne. no_error) return

    ! read the Cal_Coeff_Mie struct
    call read_CalCoeffMie_fr_buffbinfile(BufferedFile, &
                        CAL_DS%Cal_Coeff_Mie, error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine Read_CAL_DS_Buff
    !  #]
  subroutine Fill_CAL_DS_with_Dummy_data(CAL_DS,error_flag)
    !  #[
    TYPE(CAL_DS_type), intent(inout) :: CAL_DS
    integer,           intent(out)   :: error_flag

    ! local variables
    integer :: i,j,k,si,sj,sk,c
    
    error_flag = no_error
    
    si = size(CAL_DS%P_Grid)
    DO i=1,si
       CAL_DS%P_Grid(i) = i
    END DO
    si = size(CAL_DS%T_Grid)
    DO i=1,si
       CAL_DS%T_Grid(i) = int(i,IntAus)
    END DO
    si = size(CAL_DS%Fd_Grid)
    DO i=1,si
       CAL_DS%Fd_Grid(i)=i
    END DO
    si = size(CAL_DS%F_FP)
    DO i=1,si
       CAL_DS%F_FP(i)=i
    END DO
    si = size(CAL_DS%TA_FP)
    DO i=1,si
       CAL_DS%TA_FP(i)=i
    END DO
    si = size(CAL_DS%TB_FP)
    DO i=1,si
       CAL_DS%TB_FP(i)=i
    END DO
    si = size(CAL_DS%Tmie_FP)
    DO i=1,si
       CAL_DS%Tmie_FP(i)=i
    END DO

    c=0
    CAL_DS%Cal_Coeff_Ray%K_ray = real(c,FAdoxy)
    si = size(CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    DO i=1,si
       sj=size(CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(1)%Cal_Coeff_Ray_PT)
       DO j=1,sj
          sk=size(CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(1)%&
                         Cal_Coeff_Ray_PT(1)%Cal_Coeff_Ray_PTFd)
          DO k=1,sk
             c=c+1
             CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(i)%&
                  Cal_Coeff_Ray_PT(j)%Cal_Coeff_Ray_PTFd(k)%C1 = real(c,FAdoxy)
             c=c+1
             CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(i)%&
                  Cal_Coeff_Ray_PT(j)%Cal_Coeff_Ray_PTFd(k)%C4 = real(c,FAdoxy)
          END DO
       END DO
    END DO

    c=0
    CAL_DS%Cal_Coeff_Mie%K_mie = real(c,FAdoxy)
    si = size(CAL_DS%Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
    DO i=1,si
       c=c+1
       CAL_DS%Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C2 = real(c,FAdoxy)
       c=c+1
       CAL_DS%Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C3 = real(c,FAdoxy)
    END DO

  end subroutine Fill_CAL_DS_with_Dummy_data
    !  #]
  subroutine Check_CAL_DS_with_Dummy_data(CAL_DS,error_flag)
    !  #[
    TYPE(CAL_DS_type), intent(in)  :: CAL_DS
    integer,           intent(out) :: error_flag

    ! local variables
    integer                 :: i,j,k,si,sj,sk,c
    real(FAdoxy), parameter :: eps = 1.e-9
    real(FAdoxy)            :: diff
    error_flag = no_error
    
    si = size(CAL_DS%P_Grid)
    DO i=1,si
       IF (CAL_DS%P_Grid(i) .ne. i) error_flag = error_programming
    END DO
    si = size(CAL_DS%T_Grid)
    DO i=1,si
       IF (CAL_DS%T_Grid(i) .ne. i) error_flag = error_programming
    END DO
    si = size(CAL_DS%Fd_Grid)
    DO i=1,si
       IF (CAL_DS%Fd_Grid(i) .ne. i) error_flag = error_programming
    END DO
    si = size(CAL_DS%F_FP)
    DO i=1,si
       IF (CAL_DS%F_FP(i) .ne. i) error_flag = error_programming
    END DO
    si = size(CAL_DS%TA_FP)
    DO i=1,si
       diff = CAL_DS%TA_FP(i) - i
       IF (abs(diff) .gt. eps) error_flag = error_programming
    END DO
    si = size(CAL_DS%TB_FP)
    DO i=1,si
       diff = CAL_DS%TB_FP(i) - i
       IF (abs(diff) .gt. eps) error_flag = error_programming
    END DO
    si = size(CAL_DS%Tmie_FP)
    DO i=1,si
       diff = CAL_DS%Tmie_FP(i) - i
       IF (abs(diff) .gt. eps) error_flag = error_programming
    END DO

    c=0
    diff = CAL_DS%Cal_Coeff_Ray%K_ray - c
    if (abs(diff) .gt. eps) error_flag = error_programming

    si = size(CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    DO i=1,si
       sj=size(CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(1)%Cal_Coeff_Ray_PT)
       DO j=1,sj
          sk=size(CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(1)%&
                         Cal_Coeff_Ray_PT(1)%Cal_Coeff_Ray_PTFd)
          DO k=1,sk
             c=c+1
             diff = CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(i)%&
                           Cal_Coeff_Ray_PT(j)%Cal_Coeff_Ray_PTFd(k)%C1 - c
             if (abs(diff) .gt. eps) error_flag = error_programming
             c=c+1
             diff = CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(i)%&
                           Cal_Coeff_Ray_PT(j)%Cal_Coeff_Ray_PTFd(k)%C4 - c
             if (abs(diff) .gt. eps) error_flag = error_programming
          END DO
       END DO
    END DO

    c=0
    diff = CAL_DS%Cal_Coeff_Mie%K_mie - c
    if (abs(diff) .gt. eps) error_flag = error_programming

    si = size(CAL_DS%Cal_Coeff_Mie%Cal_Coeff_Mie_Fd)
    DO i=1,si
       c=c+1
       diff = CAL_DS%Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C2 - c
       if (abs(diff) .gt. eps) error_flag = error_programming
       c=c+1
       diff = CAL_DS%Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(i)%C3 - c
       if (abs(diff) .gt. eps) error_flag = error_programming
    END DO

  end subroutine Check_CAL_DS_with_Dummy_data
    !  #]
  !---------------------------------------------
  subroutine Init_AuxCal_DataStructure(AuxCal, error_flag)
    !  #[
    TYPE(AuxCal_DataType), intent(out) :: AuxCal     ! output
    integer,               intent(out) :: error_flag ! output

    ! init
    error_flag = no_error

    ! init the module datastructure
    nullify(AuxCal%FH)
    nullify(AuxCal%MPH)
    nullify(AuxCal%SPH)

    ! the attached dataset
    nullify(AuxCal%CAL_DS)

  end subroutine Init_AuxCal_DataStructure
    !  #]
  subroutine Delete_AuxCal_DataStructure(AuxCal)
    !  #[
    TYPE(AuxCal_DataType), intent(inout) :: AuxCal ! input/output
    ! (contents will be deallocated after this routine)

    ! clean up the header datastructures
    IF (associated(AuxCal%SPH)) call Delete_AuxCal_SPH(AuxCal%SPH)

    IF (associated(AuxCal%FH))  deallocate(AuxCal%FH)
    IF (associated(AuxCal%MPH)) deallocate(AuxCal%MPH)
    IF (associated(AuxCal%SPH)) deallocate(AuxCal%SPH)

    ! clean up the dataset
    IF (associated(AuxCal%CAL_DS)) THEN
       call Delete_CAL_DS(AuxCal%CAL_DS)
       deallocate(AuxCal%CAL_DS)
    END IF

  end subroutine Delete_AuxCal_DataStructure
    !  #]
  subroutine Print_AuxCal_DataStructure(AuxCal,prefix,PrintAll,error_flag)
    !  #[ ascii output to screen
    ! WARNING: PrintAll=.true. will generate about 57 MB ascii output !!!

    TYPE(AuxCal_DataType), intent(in)  :: AuxCal     ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    call AsciiWrite_AuxCal_DataStructure(AuxCal,fileunit_stdout,&
                                         prefix,PrintAll,error_flag)

  end subroutine Print_AuxCal_DataStructure
    !  #]
  subroutine AsciiWrite_AuxCal_DataStructure(AuxCal,fileunit,prefix,PrintAll, &
                                             error_flag)
    !  #[ ascii output to file
    ! WARNING: PrintAll=.true. will generate about 57 MB ascii output !!!

    TYPE(AuxCal_DataType), intent(in)  :: AuxCal     ! input
    integer,               intent(in)  :: fileunit   ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    ! local variable
    character(len=15)  :: name

    ! init
    error_flag = no_error

    name = "%FH"
    IF (associated(AuxCal%FH)) THEN
       call AsciiWrite_FH(AuxCal%FH,fileunit,trim(prefix)//trim(name),&
                          error_flag)
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated2)
    END IF

    name = "%MPH"
    IF (associated(AuxCal%MPH)) THEN
       call AsciiWrite_MPH(AuxCal%MPH,fileunit,trim(prefix)//trim(name),&
                           error_flag)
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated2)
    END IF

    name = "%SPH"
    IF (associated(AuxCal%SPH)) THEN
       call AsciiWrite_AuxCal_SPH(AuxCal%SPH,fileunit,&
                                  trim(prefix)//trim(name),error_flag)
       IF (error_flag .ne. no_error) return
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated2)
    END IF

    name = "%CAL_DS"
    IF (associated(AuxCal%CAL_DS)) THEN
       call AsciiWrite_CAL_DS(AuxCal%CAL_DS,fileunit,&
                              trim(prefix)//trim(name),PrintAll,error_flag)
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//trim(name)//trim(not_associated2)
    END IF

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_AyxCal_DataStructure: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_AuxCal_DataStructure
    !  #]
  function GetByteSize_AuxCal_DataStr_KVT(AuxCal) result(c_bytesize)
    !  #[
    TYPE(AuxCal_DataType), intent(in)  :: AuxCal     ! input
    integer                            :: c_bytesize ! result

    c_bytesize = 0
    c_bytesize = c_bytesize + GetByteSize_MPH_KVT()
    c_bytesize = c_bytesize + GetByteSize_AuxCal_SPH_KVT()

    IF (associated(AuxCal%CAL_DS)) THEN
       c_bytesize = c_bytesize + GetByteSize_CAL_DS(AuxCal%CAL_DS)
    ELSE
       print *,"WARNING in GetByteSize_AuxCal_DataStruct_KVT():"
       print *,"AuxCal%CAL_DS [seems not associated]"
       print *,"determining the size of this datatruct is not possible !!"
    END IF

  end function GetByteSize_AuxCal_DataStr_KVT
    !  #]
  !---------------------------------------------
end module AuxCal_DataStructure
