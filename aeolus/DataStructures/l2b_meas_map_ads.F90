module L2B_Meas_Map_ADS
  !  #[ Documentation
  !
  !     a module to handle the Measurement Map datatype
  !     that records which measurements from the L1B data
  !     were used to produce which L2B observations.
  !     
  !     as defined in TN2.1, version 1.1 (14-2-2005), 
  !     sec...., p...., tables ...
  !
  !  Written by J. de Kloe, KNMI 
  !  created:     13-Nov-2005
  !
  !  History:
  !  28-Nov-2005 P. Poli    Added routine Write_Meas_Map
  !  10-Jan-2006 P. Poli    Added routine Read_Meas_Map
  !  30-Mar-2006 J. de Kloe Added AsciiWrite routines and added
  !                         N_Meas_to_write parameter to Write_Meas_Map
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  24-Jul-2008 J. de Kloe add some testdata to initialise the map
  !  24-Jul-2008 J. de Kloe added LogWrite_Meas_Map routine
  !  28-Mar-2011 J. de Kloe wire print to asciiwrite subroutines
  !  29-Mar-2011 J. de Kloe replace print statements by logmsg calls
  !  01-Sep-2011 J. de Kloe more consistent use of N_range_gates constant
  !  07-Sep-2011 J. de Kloe add Which_L1B_BRC, Which_L1B_Meas_within_this_BRC
  !                         and P to the Row structure
  !  13-Sep-2011 J. de Kloe change counters for meas. to IntAus
  !  10-Nov-2011 J. de Kloe phase out use of N_Meas_Max
  !  23-Nov-2011 J. de Kloe added use statements for some IntAul routines
  !  03-Feb-2012 J. de Kloe phase out which_L2B_Obs field
  !  09-Feb-2012 J. de Kloe rename from meas_map to l2b_meas_map_ads
  !  15-Feb-2012 J. de Kloe adapt to changes in l2bc_datastructure
  !  08-Mar-2012 J. de Kloe simplified to 1D: removed rows, removed all
  !                         pointers and fixed its size.
  !  03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       IntAuc, c_bytelen_IntAuc, maxlen_IntAuc, SetIntAuc, &
       IntAul, c_bytelen_IntAul, maxlen_IntAul, SetIntAul, &
       IntAus, c_bytelen_IntAus, maxlen_IntAus, SetIntAus, &
       IntAs,  c_bytelen_IntAs,  missing_indicator_IntAl, &
       IntAl, missing_indicator_IntAus, missing_indicator_intaul, &
       write_IntAuc_to_bin_file, read_IntAuc_from_bin_file, &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file, &
       write_IntAul_to_bin_file, read_IntAul_from_bin_file, &
       DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       SetIntAus_or_missing,  &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file, &
       write_SpareBytes_to_bin_file,   read_SpareBytes_from_bin_file
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file
  USE LunManager, only: fileunit_stdout, get_filename
  USE AeolusConstants, only: N_Range_Gates
  USE StringTools, only: chararray2string
  !  #]
  !  #[ type definitions

  implicit none

  TYPE Meas_Map_Bin_type
     !  #[
     ! store for each Bin of a L1B Measurement to which L2B wind result
     ! it contributed. Using this reference number the Observation
     ! properties, type and wind result can be traced in the L2B_Mie_MDS
     ! and L2B_Rayleigh_MDS datasets
     ! It is set to 0 if it was not used. 
     integer(IntAul) :: Which_L2B_Wind_id
     !
     ! Question: should we also refer to profile id's here?
     ! It seems not really necessary to me.
     ! All wind id's are unique, so a profile
     ! can always be found for each wind id by scanning along all profiles.
     !
     ! Store for each Bin of a L1B Measurement to how much it contributed
     ! to the L2B wind accumulation to which it was assigned, 
     ! This is the weight, and is a value between 0-1000.
     ! (it will also be set to 0 if the measurement was not used)
     integer(IntAus) :: Weight
     ! this will be floor(1000/N) of the nr of cases for this class
     ! at this level
     !
     ! Since each range-bin of each L1B measurement can only be classified
     ! in a single unique way, only one weight needs to be stored.
     ! All other weights for the other possible classes at this rangebin
     ! level for the other measurements in the same L2B group are to be 
     ! taken as zero.
  END TYPE Meas_Map_Bin_type
     !  #]

  TYPE Meas_Map_type
     !  #[
     ! see sec. 5.5, table 21, p. 22, of TN2.1, vers. 1.2, 06-09-2005
     TYPE(Meas_Map_Bin_Type), dimension(N_Range_Gates) :: Bin
  END TYPE Meas_Map_type
     !  #]

  TYPE L2B_Meas_Map_ADS_type
     !  #[
     ! see sec. ..., table ... of L2B IODD, v..., dated ...
     type(DateTimeType)  :: Start_of_Obs_DateTime    ! UTC

     ! define for each L1B Measurement a datastructure to store
     ! which L1B measurements were used for creating which 
     ! L2B WindResult on a given rangebin level and what weight was used
     TYPE(Meas_Map_type) :: Mie_Map_of_L1B_Meas_Used
     ! ditto for Rayleigh
     TYPE(Meas_Map_type) :: Rayleigh_Map_of_L1B_Meas_Used
     !
     ! 8 spare bytes
     !
  END type L2B_Meas_Map_ADS_type
     !  #]
  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_Meas_Map_Bin(Bin)
    !  #[
    TYPE(Meas_Map_Bin_type), intent(out) :: Bin  ! output

    Bin%which_L2B_Wind_id = 0_IntAul ! missing_indicator_IntAul ! 0_IntAul
    Bin%Weight            = 0_IntAus ! missing_indicator_IntAus ! 0_IntAus

  end subroutine Init_Meas_Map_Bin
    !  #]
  subroutine Print_Meas_Map_Bin(Bin,prefix,error_flag)
    !  #[
    TYPE(Meas_Map_Bin_type), intent(in)  :: Bin        ! input
    character(len=*),        intent(in)  :: prefix     ! input
    integer,                 intent(out) :: error_flag ! output

    call AsciiWrite_Meas_Map_Bin(Bin,fileunit_stdout,prefix,error_flag)

  end subroutine Print_Meas_Map_Bin
    !  #]
  subroutine AsciiWrite_Meas_Map_Bin(Bin,fileunit,prefix,error_flag)
    !  #[
    TYPE(Meas_Map_Bin_type), intent(in)  :: Bin        ! input
    integer,                 intent(in)  :: fileunit   ! input
    character(len=*),        intent(in)  :: prefix     ! input
    integer,                 intent(out) :: error_flag ! output
                            
    ! local variables
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_IntAus) :: str_IntAus

    call SetIntAul(Bin%which_L2B_Wind_id,str_IntAul,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_L2B_Wind_id = "//trim(str_IntAul)

    call SetIntAus(Bin%Weight,str_IntAus,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Weight         = "//trim(str_IntAus)
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_Map_Bin: "//&
         "error while writing to outputfile: "//get_filename(fileunit))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Meas_Map_Bin
    !  #]
  ! see also a similar function in working_datastructure.F90
  function Which_L2B_Wind_id_to_Char(which_L2B_Wind_id) result(c)
    !  #[
    integer, intent(in) :: Which_L2B_Wind_id ! input
    character(len=1)    :: c                 ! output

    ! copy the numerical value to a 1 digit string

    ! for values between 0-9 the digit is printed.
    ! for larger values characters 'A' through 'Z' are printed
    ! for even larger values characters 'a' through 'z' are printed
    ! if we have more than 61 wind results per group a '?' is 
    ! returned.

    c = ' '
    IF ( (which_L2B_Wind_id .ge. 0) .and. &
         (which_L2B_Wind_id .le. 9)       ) THEN
       c = achar(ichar('0')+which_L2B_Wind_id)
       !write(c,"(i1)") which_L2B_Wind_id
    ELSE IF ( (which_L2B_Wind_id .ge. 10) .and. &
              (which_L2B_Wind_id .le. 35)       ) THEN
       c = achar(ichar('A')+which_L2B_Wind_id-10)
    ELSE IF ( (which_L2B_Wind_id .ge. 36) .and. &
              (which_L2B_Wind_id .le. 61)       ) THEN
       c = achar(ichar('A')+which_L2B_Wind_id-36)
    ELSE IF (which_L2B_Wind_id .eq. -1) THEN
       c = '.' ! signals missing/unused
    ELSE
       c = '?' ! signals value out of range
    END IF

  end function Which_L2B_Wind_id_to_Char
    !  #]
  function Get_ByteSize_Meas_Map_Bin() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result
    
    c_bytesize = 1*c_bytelen_IntAul + &
                 1*c_bytelen_IntAus     ! 2 items in total

    ! typical sizes:
    ! fortran size = 8+4 = 12 bytes
    ! c       size = 4+2 =  6 bytes

  end function Get_ByteSize_Meas_Map_Bin
    !  #]
  subroutine Write_Meas_Map_Bin(fileunit,Bin,error_flag)
    !  #[
    !integer,                 intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Meas_Map_Bin_type), intent(in)  :: Bin
    integer,                 intent(out) :: error_flag

    call write_IntAul_to_bin_file(fileunit, Bin%Which_L2B_Wind_id,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAus_to_bin_file(fileunit, Bin%Weight,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_Meas_Map_Bin")
    return

  end subroutine Write_Meas_Map_Bin
  !  #]
  subroutine Read_Meas_Map_Bin(fileunit,Bin,error_flag)
    !  #[
    !integer,                 intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Meas_Map_Bin_type), intent(inout) :: Bin
    integer,                 intent(out)   :: error_flag

    call read_IntAul_from_bin_file(fileunit, Bin%Which_L2B_Wind_id,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAus_from_bin_file(fileunit, Bin%Weight,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_Meas_Map_Bin")
    return

  end subroutine Read_Meas_Map_Bin
  !  #]
  !---------------------------------------------------------------------
  subroutine Init_Meas_Map(Map)
    !  #[
    TYPE(Meas_Map_type), intent(out) :: Map           ! output

    ! local variable
    integer :: r
    
    DO r=1,N_Range_Gates
       call Init_Meas_Map_Bin(Map%Bin(r))
    END DO

  end subroutine Init_Meas_Map
    !  #]
  subroutine Print_Meas_Map(Map,prefix,PrintAll,error_flag)
    !  #[
    TYPE(Meas_Map_type), intent(in)  :: Map         ! input
    character(len=*),    intent(in)  :: prefix      ! input
    logical,             intent(in)  :: PrintAll    ! input
    integer,             intent(out) :: error_flag  ! output

    call AsciiWrite_Meas_Map(Map,fileunit_stdout,prefix,&
                             PrintAll,error_flag)

  end subroutine Print_Meas_Map
    !  #]

  function Meas_Map_Bin_to_Char(Map,r) result(c)
    !  #[
    TYPE(Meas_Map_type), intent(in) :: Map  ! input
    integer,             intent(in) :: r    ! input
    character(len=1)                :: c    ! result

    ! local variables
    integer :: code_to_use

    ! Which_L2B_wind_id can have much higher numbers than the
    ! old style Observation counter, so may easily run out of the range 
    ! of printable codes (0..9A..Za..z) defined in Which_L2B_Wind_id_to_Char
    ! Therefore wrap around using modulo 61 (assuming these results
    ! will be separated far enough not to cause confusion)

    ! Alternatively: extract classification type and display that one.
    ! However, for that we need the information stored in the
    ! l2b_mie_mds and l2b_rayleigh_mds datasets. Making this one dependent
    ! on those seems not a very good idea, so probably these map routines
    ! will need to be moved into l2bc_datastructure ...

    code_to_use = int(Map%Bin(r)%Which_L2B_wind_id)
    code_to_use = modulo(code_to_use,61)
    c = Which_L2B_Wind_id_to_Char(code_to_use)

  end function Meas_Map_Bin_to_Char
    !  #]
  subroutine AsciiWrite_Meas_Map(Map,fileunit,prefix,PrintAll,&
                                 error_flag)
    !  #[
    TYPE(Meas_Map_type), intent(in)  :: Map         ! input
    integer,             intent(in)  :: fileunit    ! input
    character(len=*),    intent(in)  :: prefix      ! input
    logical,             intent(in)  :: PrintAll    ! input
    integer,             intent(out) :: error_flag  ! output

    ! local variables
    character(len=2) :: str_cntr
    integer          :: r,step

    ! init
    error_flag = no_error

    ! just do a flat print of all elements
    IF (PrintAll) THEN
       step=1
    ELSE
       step=N_Range_Gates-1
    END IF
    DO r=1,N_Range_Gates,step
       write(str_cntr,"(i2.2)",err=998) r
       call AsciiWrite_Meas_Map_Bin(Map%Bin(r),fileunit,&
            trim(prefix)//"%Bin("//trim(str_cntr)//")", error_flag)
    END DO

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Meas_Map: "//&
         "could not convert integer to string ...")
    error_flag = error_programming
    return

  end subroutine AsciiWrite_Meas_Map
    !  #]
  subroutine AsciiWrite_2D_Meas_Map(MapArray,fileunit,prefix,error_flag)
    !  #[
    TYPE(Meas_Map_type), dimension(:), intent(in)  :: MapArray ! input
    integer,             intent(in)  :: fileunit    ! input
    character(len=*),    intent(in)  :: prefix      ! input
    integer,             intent(out) :: error_flag  ! output

    ! local variables
    character(len=1), dimension(:), pointer :: BinRowString
    character(len=1), dimension(:), pointer :: MeasString1
    character(len=1), dimension(:), pointer :: MeasString2
    character(len=1), dimension(:), pointer :: MeasString3
    character(len=1) :: c
    integer          :: r,m,a
    integer          :: N_Meas0, AllocStatus
    logical          :: out_of_range_detected

    ! init
    error_flag = no_error

    ! print the map in 2 dimensional layout
    
    ! allocate
    N_Meas0 = size(MapArray)
    allocate(BinRowString(N_Meas0), MeasString1(N_Meas0), &
             MeasString2(N_Meas0), MeasString3(N_Meas0), &
             stat=AllocStatus)
    if (AllocStatus .ne. 0) then
       error_flag = error_allocate
       return
    end if

    ! init
    BinRowString(:)=' '
    MeasString1(:)=' '
    MeasString2(:)=' '
    MeasString3(:)=' '
    
    DO m=1,N_Meas0 
       a=m/10
       write(MeasString1(m),"(i1)",err=998) a
       a=m-10*a
       write(MeasString2(m),"(i1)",err=998) a
       write(MeasString3(m),"(a1)",err=998) '-'
    END DO
       
    write(fileunit,"(a)",          err=999) trim(prefix)//":"
    write(fileunit,"(7x,a)",       err=999) &
         chararray2string(MeasString3(1:N_Meas0))
    write(fileunit,"('Meas:  ',a)",err=999) &
         chararray2string(MeasString1(1:N_Meas0))
    write(fileunit,"(7x,a)",       err=999) &
         chararray2string(MeasString2(1:N_Meas0))
    write(fileunit,"(7x,a)",       err=999) &
         chararray2string(MeasString3(1:N_Meas0))
    
    out_of_range_detected = .false.
    DO r=1,N_Range_Gates
       DO m=1,N_Meas0
          c = Meas_Map_Bin_to_Char(MapArray(m),r)
          BinRowString(m) = c
          if (c .eq. '?') then
             ! allow warning about out of range id numbers
             out_of_range_detected = .true.
          end if
       END DO
       write(fileunit,"('bin ',i2,':',a)",err=999) r, &
            chararray2string(BinRowString(1:N_Meas0))
    END DO
       
    write(fileunit,"(7x,a)",       err=999) &
         chararray2string(MeasString3(1:N_Meas0))
    write(fileunit,"('Meas:  ',a)",err=999) &
         chararray2string(MeasString1(1:N_Meas0))
    write(fileunit,"(7x,a)",       err=999) &
         chararray2string(MeasString2(1:N_Meas0))
    write(fileunit,"(7x,a)",       err=999) &
         chararray2string(MeasString3(1:N_Meas0))
    
    if (out_of_range_detected) then
       call logmsg(log_warn,"Warning in AsciiWrite_Meas_Map: "//&
            "codes seem out of possible character range. Meas. Map may not be "//&
            "displayed correctly...")
    end if
    
    ! deallocate
    deallocate(BinRowString, MeasString1, MeasString2, MeasString3)
    
    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Meas_Map: "//&
         "could not write data to the MeasString variable ...")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_Map: "//&
         "error while writing to outputfile: "//get_filename(fileunit))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_2D_Meas_Map
    !  #]
  subroutine LogWrite_2D_Meas_Map(MapArray,prefix,error_flag)
    !  #[
    TYPE(Meas_Map_type), dimension(:), intent(in) :: MapArray ! input
    character(len=*),    intent(in)  :: prefix      ! input
    integer,             intent(out) :: error_flag  ! output

    ! local variables
    character(len=1), dimension(:), pointer :: BinRowString
    character(len=1), dimension(:), pointer :: MeasString1
    character(len=1), dimension(:), pointer :: MeasString2
    character(len=1), dimension(:), pointer :: MeasString3
    character(len=1)          :: c
    character(len=2)          :: r_txt
    integer                   :: r,m,a
    integer                   :: N_Meas0, AllocStatus

    ! init
    error_flag = no_error

    ! print the map in 2 dimensional layout to the logfile

    ! allocate
    N_Meas0 = size(MapArray)
    allocate(BinRowString(N_Meas0), MeasString1(N_Meas0), &
             MeasString2(N_Meas0), MeasString3(N_Meas0), &
             stat=AllocStatus)
    if (AllocStatus .ne. 0) then
       error_flag = error_allocate
       return
    end if

    ! init
    BinRowString(:)=' '
    MeasString1(:)=' '
    MeasString2(:)=' '
    MeasString3(:)=' '
       
    DO m=1,N_Meas0 
       a=m/10
       write(MeasString1(m),"(i1)",err=998) a
       a=m-10*a
       write(MeasString2(m),"(i1)",err=998) a
       write(MeasString3(m),"(a1)",err=998) '-'
    END DO
       
    call logmsg(log_debug,trim(prefix)//":")
    call logmsg(log_debug,"       "//chararray2string(MeasString3(1:N_Meas0)))
    call logmsg(log_debug,"Meas:  "//chararray2string(MeasString1(1:N_Meas0)))
    call logmsg(log_debug,"       "//chararray2string(MeasString2(1:N_Meas0)))
    call logmsg(log_debug,"       "//chararray2string(MeasString3(1:N_Meas0)))
    
    DO r=1,N_Range_Gates
       DO m=1,N_Meas0
          c = Meas_Map_Bin_to_Char(MapArray(m),r)
          BinRowString(m) = c
       END DO
       write(r_txt,"(i2)",err=999) r
       call logmsg(log_debug,"bin "//r_txt//":"//&
            chararray2string(BinRowString(1:N_Meas0)))
    END DO
    
    call logmsg(log_debug,"       "//chararray2string(MeasString3(1:N_Meas0)))
    call logmsg(log_debug,"Meas:  "//chararray2string(MeasString1(1:N_Meas0)))
    call logmsg(log_debug,"       "//chararray2string(MeasString2(1:N_Meas0)))
    call logmsg(log_debug,"       "//chararray2string(MeasString3(1:N_Meas0)))
    
    ! deallocate
    deallocate(BinRowString, MeasString1, MeasString2, MeasString3)

    return

998 call logmsg(log_error,"conversion error in LogWrite_Meas_Map: "//&
         "could not write data to the MeasString variable ...")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"conversion error in LogWrite_Meas_Map: "//&
         "could not write r to the r_txt variable ...")
    error_flag = error_writing_file
    return

  end subroutine LogWrite_2D_Meas_Map
    !  #]
  subroutine Write_Meas_Map(fileunit,Map,error_flag)
    !  #[
    !integer,             intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Meas_Map_type), intent(in)  :: Map
    integer,             intent(out) :: error_flag

    ! local variables 
    integer           :: r

    error_flag = no_error

    DO r=1,N_Range_Gates
       call Write_Meas_Map_Bin(fileunit, Map%Bin(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    return

998 call logmsg(log_error,"ABORTING subroutine Write_Meas_Map")
    return

  end subroutine Write_Meas_Map
  !  #]
  subroutine Read_Meas_Map(fileunit,Map,error_flag)
    !  #[
    !integer,             intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Meas_Map_type), intent(inout) :: Map
    integer,             intent(out)   :: error_flag

    ! local variables 
    integer           :: r

    error_flag = no_error

    DO r=1,N_Range_Gates
       call Read_Meas_Map_Bin(fileunit, Map%Bin(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    return

998 call logmsg(log_error,"ABORTING subroutine Read_Meas_Map")
    return

  end subroutine Read_Meas_Map
  !  #]
  function Get_ByteSize_Meas_Map() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = N_Range_Gates * Get_ByteSize_Meas_Map_Bin()

    ! typical sizes:
    ! fortran size = 24*12 = 288 bytes
    ! c       size = 24* 6 = 144 bytes

  end function Get_ByteSize_Meas_Map
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2B_Meas_Map_ADS(L2B_Meas_Map_ADS)
    !  #[
    TYPE(L2B_Meas_Map_ADS_type), intent(out) :: L2B_Meas_Map_ADS

    call InitDateTime(L2B_Meas_Map_ADS%Start_of_Obs_DateTime)
    call Init_Meas_Map(L2B_Meas_Map_ADS%Mie_Map_of_L1B_Meas_Used)
    call Init_Meas_Map(L2B_Meas_Map_ADS%Rayleigh_Map_of_L1B_Meas_Used)

  end subroutine Init_L2B_Meas_Map_ADS
    !  #]
  subroutine Print_L2B_Meas_Map_ADS(L2B_Meas_Map_ADS,prefix,&
                                    PrintAll,error_flag)
    !  #[
    TYPE(L2B_Meas_Map_ADS_type), intent(in) :: L2B_Meas_Map_ADS ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_L2B_Meas_Map_ADS(L2B_Meas_Map_ADS,fileunit_stdout,&
                                     prefix,PrintAll,error_flag)
    
  end subroutine Print_L2B_Meas_Map_ADS
    !  #]
  subroutine AsciiWrite_L2B_Meas_Map_ADS(L2B_Meas_Map_ADS,fileunit,&
                                         prefix,PrintAll,error_flag)
    !  #[
    TYPE(L2B_Meas_Map_ADS_type), intent(in) :: L2B_Meas_Map_ADS ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output
    
    ! local variables
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    if (DateTimeMissing(L2B_Meas_Map_ADS%start_of_obs_datetime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(L2B_Meas_Map_ADS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call AsciiWrite_Meas_Map(L2B_Meas_Map_ADS%Mie_Map_of_L1B_Meas_Used,&
         fileunit,prefix=trim(prefix)//"%Mie_Map_of_L1B_Meas_Used",&
         PrintAll=PrintAll, error_flag=error_flag)

    call AsciiWrite_Meas_Map(L2B_Meas_Map_ADS%Rayleigh_Map_of_L1B_Meas_Used,&
         fileunit,prefix=trim(prefix)//"%Rayleigh_Map_of_L1B_Meas_Used",&
         PrintAll=PrintAll, error_flag=error_flag)
    
    return

    999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Meas_Map_ADS: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Meas_Map_ADS
    !  #]
  subroutine Write_L2B_Meas_Map_ADS(fileunit, L2B_Meas_Map_ADS, &
                                    error_flag)
    !  #[
    !integer, intent(in)  :: fileunit ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Meas_Map_ADS_type), intent(in) :: L2B_Meas_Map_ADS ! input
    integer, intent(out) :: error_flag      ! output
    
    ! local variable
    integer :: nr_of_zero_bytes

    error_flag = no_error

    ! Start_of_Obs_DateTime
    call write_DateTime_to_bin_file(fileunit, &
         L2B_Meas_Map_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_Meas_Map(fileunit,&
                        L2B_Meas_Map_ADS%Mie_Map_of_L1B_Meas_Used,&
                        error_flag)
    if (error_flag .ne. no_error) goto 998

    call Write_Meas_Map(fileunit,&
                        L2B_Meas_Map_ADS%Rayleigh_Map_of_L1B_Meas_Used,&
                        error_flag)
    if (error_flag .ne. no_error) goto 998

    ! 8 spare bytes
    nr_of_zero_bytes = 8
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Meas_Map_ADS")
    return
    
  end subroutine Write_L2B_Meas_Map_ADS
    !  #]
  subroutine Read_L2B_Meas_Map_ADS(fileunit, L2B_Meas_Map_ADS, error_flag)
    !  #[
    !integer, intent(in)  :: fileunit ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Meas_Map_ADS_type), intent(inout) :: L2B_Meas_Map_ADS ! output
    integer, intent(out) :: error_flag      ! output
    
    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    ! Start_of_Obs_DateTime
    call read_DateTime_from_bin_file(fileunit, &
         L2B_Meas_Map_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_Meas_Map(fileunit,&
                       L2B_Meas_Map_ADS%Mie_Map_of_L1B_Meas_Used,&
                       error_flag)
    if (error_flag .ne. no_error) goto 998

    call Read_Meas_Map(fileunit,&
                       L2B_Meas_Map_ADS%Rayleigh_Map_of_L1B_Meas_Used,&
                       error_flag)
    if (error_flag .ne. no_error) goto 998

    ! 8 spare bytes
    nr_of_zero_bytes = 8
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Meas_Map_ADS")
    return
    
  end subroutine Read_L2B_Meas_Map_ADS
    !  #]
  function Get_ByteSize_L2B_Meas_Map_ADS() result(c_bytesize)
    !  #[
    integer                                 :: c_bytesize       ! result

    c_bytesize = c_bytelen_DateTime + &
                 2*Get_ByteSize_Meas_Map() + &
                 8 ! spare bytes

    ! typical sizes:
    ! memory size = 20  + 2*288     = 596 bytes
    ! file   size = 12  + 2*144 + 8 = 308 bytes

  end function Get_ByteSize_L2B_Meas_Map_ADS
    !  #]
  !---------------------------------------------------------------------
end module L2B_Meas_Map_ADS
