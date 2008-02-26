module AMD_DataStructure
  !  #[ Description
  !     a module to define the datastructure 
  !     for auxiliary meteorological data
  !     as used by the L2A and L2B processors,
  !     and the routines needed for initialisation, allocation
  !     and deallocation of all data structs inside it.
  !     
  !     created:     31-Jan-2006, by: David Tan, ECMWF
  !     based on:    L2B_DataStructure by Jos de Kloe.
  !
  !     Modifications
  !      D. Tan     31-Jan-2006 Original version
  !      D. Tan     02-Feb-2006 Activate both off_nadir datasets.
  !      P. Poli    07-Feb-2006 Implemented writing and headers handling
  !      D. Tan     14-Feb-2006 Change default validity period
  !      J. de Kloe 20-Feb-2006 some small corrections to prevent memory leaks
  !      J. de Kloe 20-Feb-2006 adapted to changes in the XML_module
  !      J. de Kloe 22-Feb-2006 Change precision, r_ to r8_.
  !      J. de Kloe 06-Mar-2006 removed use of program_abort
  !      D. Tan     14-Mar-2006 Activate nadir datasets.
  !      D. Tan     12-May-2006 Null use of ParKind1 module
  !      P. Poli    26-Jul-2006 Added reset of AMD%*H_is_available in Delete
  !      P. Poli    17-Aug-2006 Removed obsolete variables
  !      P. Poli    18-Sep-2006 Call routine Fill_L2B_AMD_SPH_items
  !      J. de Kloe 23-Apr-2007 phase out fillwithzeros code
  !      J. de Kloe 24-Apr-2007 phase out SummaryVars
  !      J. de Kloe 30-Jul-2007 adapt to changed interface of Fill_FH_Items
  !
  !  #]
  !  #[ modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE FixedHeader, only: FH_type, Init_FH, &
! Print_FH, 
                         Fill_FH_items, running_at_LOCAL_MET_INST, file_type_AMD
  USE MainProductHeader, only: MPH_type, Init_MPH, Print_MPH, &
                               Fill_MPH_items, &
                               Fill_L2B_MPH_From_L1B_MPH, &
                               GetByteSize_MPH_KVT
  USE L2B_AMD_SPH, only: L2B_AMD_SPH_type, Init_L2B_AMD_SPH, &
                         Fill_L2B_AMD_SPH_items, &
                         Delete_L2B_AMD_SPH, Print_L2B_AMD_SPH, &
                         GetByteSize_AMD_SPH_KVT
  USE AMD_Met_MDS, only: AMD_Met_MDS_type, Init_AMD_Met_MDS, &
                         Delete_AMD_Met_MDS, Print_AMD_Met_MDS, &
                         GetByteSize_AMD_Met_MDS
  USE AMD_Geoloc_ADS, only: AMD_Geoloc_ADS_type, Init_AMD_Geoloc_ADS, &
                            Print_AMD_Geoloc_ADS, &
                            GetByteSize_AMD_Geoloc_ADS
  USE L1B_DataStructure, only: L1B_DataType

  ! support modules
  USE EE_CFI_Datatypes, only: DateTimeType,&
                              InitDateTime, SetDateTime, PrintDateTime, &
                              IntAus, IntAd, IntAl, GetIntAl, IntAs, &
                              IncrementDateTime
                              ! Construct_KVT_DateTime, maxlen_DateTime_KVT
  USE numerics, only: i_, i2_, i4_, r_, r8_, missing_indicator_real
  USE ErrorHandler, only: no_error, error_programming, error_allocate
  USE Compiler_Features, only: newline

  !  #]
  !  #[ Parameter and data type definitions
  implicit none

! end of working arrays definition

  TYPE AMD_DataType
     !  #[
     ! this defines the nr of meteorological profiles available for the current BRC
     ! integer(i_) :: nr_of_profiles
     ! this defines the nr of model levels in the meteorological profiles
      integer(i_) :: nr_of_model_levels
     !
     ! DT, 31 Jan 2006
     ! Not sure why nr_of_model_levels is needed here.
     ! Retained following approach in L1B and L2B for N_Meas etc.
     ! However, is it sufficient to have such values in the SPHs?
     !
     ! datastructures used to construct the AMD output file
     logical :: FH_is_available 
     logical :: MPH_is_available 
     logical :: SPH_is_available 
     TYPE(FH_type),      pointer :: FH
     TYPE(MPH_type),     pointer :: MPH
     TYPE(L2B_AMD_SPH_type), pointer :: SPH
     !
     ! the 4 attached datasets
     TYPE(AMD_Geoloc_ADS_type),   pointer :: Geoloc_ADS_off_nadir
     TYPE(AMD_Geoloc_ADS_type),   pointer :: Geoloc_ADS_nadir
     TYPE(AMD_Met_MDS_type),      pointer :: Met_MDS_off_nadir
     TYPE(AMD_Met_MDS_type),      pointer :: Met_MDS_nadir
     !
  END TYPE AMD_DataType
     !  #]

  !  #]
  !  #[ Module interface
  !     everything is public in this module
  !  #]
contains
  !---------------------------------------------
  subroutine Init_AMD_DataStructure(AMD, N_model_levels, &
                                    error_flag)
    !  #[

    TYPE(AMD_DataType), intent(out) :: AMD ! output

    integer(i_), intent(in)  :: N_model_levels ! input
    integer(i_), intent(out) :: error_flag     ! output

    ! local variable
!    integer(i_) :: m, i
    integer(i_) :: AllocStatus

    ! init
    error_flag = no_error

    ! just copy this to the saved variable
    AMD%nr_of_model_levels = N_model_levels

!   Allocate Met_MDS_off_nadir, example based on L2B "working array"
!    IF (N_model_levels .gt. 0) THEN
!       allocate(AMD%Met_MDS_off_nadir(N_model_levels),STAT=AllocStatus)
!       IF (AllocStatus .ne. 0) THEN
!          print *,"Allocation failure in subroutine Init_AMD_DataStructure"
!          error_flag = error_allocate
!          return
!       END IF
!    ELSE
!       nullify(AMD%Met_MDS_off_nadir)
!    ENDIF

    !------------------------------------------------
    ! allocate and init the binary dataset structures
    !------------------------------------------------
!    IF (do_use_Geoloc_dataset_off_nadir) THEN
    IF (N_model_levels .ge. 0) THEN
       allocate(AMD%Geoloc_ADS_off_nadir,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_AMD_DataStructure"
          error_flag = error_allocate
          return
       END IF
       ! by setting N_model_levels=0, we indicate that no 
       ! memory is yet to be allocated. Allocation is only done after the
       ! SPH is read, because only then we know the nr of model levels
       ! in each profile
       call Init_AMD_Geoloc_ADS(AMD%Geoloc_ADS_off_nadir, &
       ! 0_IntAus, &
                                error_flag)
       IF (error_flag .ne. no_error) return
    ELSE
       nullify(AMD%Geoloc_ADS_off_nadir)
    END IF

!    IF (do_use_Geoloc_dataset_nadir) THEN
    IF (N_model_levels .ge. 0) THEN
       allocate(AMD%Geoloc_ADS_nadir,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_AMD_DataStructure"
          error_flag = error_allocate
          return
       END IF
       ! by setting N_model_levels=0, we indicate that no 
       ! memory is yet to be allocated. Allocation is only done after the
       ! SPH is read, because only then we know the nr of model levels
       ! in each profile
       call Init_AMD_Geoloc_ADS(AMD%Geoloc_ADS_nadir, &
       ! 0_IntAus, &
                                error_flag)
       IF (error_flag .ne. no_error) return
    ELSE
       nullify(AMD%Geoloc_ADS_nadir)
    END IF

!    IF (do_use_Met_dataset_off_nadir) THEN
    IF (N_model_levels .ge. 0) THEN
       allocate(AMD%Met_MDS_off_nadir,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_AMD_DataStructure"
          error_flag = error_allocate
          return
       END IF
       ! by setting N_model_levels=0, we indicate that no 
       ! memory is yet to be allocated. Allocation is only done after the
       ! SPH is read, because only then we know the nr of model levels
       ! in each profile
       call Init_AMD_Met_MDS(AMD%Met_MDS_off_nadir, 0_IntAus, error_flag)
       IF (error_flag .ne. no_error) return
    ELSE
       nullify(AMD%Met_MDS_off_nadir)
    END IF

!    IF (do_use_Met_dataset_nadir) THEN
    IF (N_model_levels .ge. 0) THEN
       allocate(AMD%Met_MDS_nadir,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_AMD_DataStructure"
          error_flag = error_allocate
          return
       END IF
       ! by setting N_model_levels=0, we indicate that no 
       ! memory is yet to be allocated. Allocation is only done after the
       ! SPH is read, because only then we know the nr of model levels
       ! in each profile
       call Init_AMD_Met_MDS(AMD%Met_MDS_nadir, 0_IntAus, error_flag)
       IF (error_flag .ne. no_error) return
    ELSE
       nullify(AMD%Met_MDS_nadir)
    END IF

    AMD%FH_is_available = .false.
    nullify(AMD%FH)
    AMD%MPH_is_available = .false.
    nullify(AMD%MPH)
    AMD%SPH_is_available = .false.
    nullify(AMD%SPH)

    ! the 4 attached datasets
    !nullify(AMD%Geoloc_ADS_off_nadir)
    !nullify(AMD%Geoloc_ADS_nadir)
    !nullify(AMD%Met_MDS_off_nadir)
    ! this one might be just allocated above, so nullifying it here
    ! is not a good idea
    !nullify(AMD%Met_MDS_nadir)

  end subroutine Init_AMD_DataStructure
    !  #]
  subroutine Delete_AMD_DataStructure(AMD)
    !  #[

    TYPE(AMD_DataType), intent(inout) :: AMD ! input/output
    ! (contents will be deallocated after this routine)

    ! local variables
!    integer(i_) :: m,i

    ! clean up the header datastructures
    IF (associated(AMD%SPH)) call Delete_L2B_AMD_SPH(AMD%SPH)

    IF (associated(AMD%FH)) deallocate(AMD%FH)
    IF (associated(AMD%MPH)) deallocate(AMD%MPH)
    IF (associated(AMD%SPH)) deallocate(AMD%SPH)

    ! clean up the datasets
!    IF (associated(AMD%Geoloc_ADS_off_nadir)) &
!         call Delete_AMD_Geoloc_ADS(AMD%Geoloc_ADS_off_nadir)
!    IF (associated(AMD%Geoloc_ADS_nadir)) &
!         call Delete_AMD_Geoloc_ADS(AMD%Geoloc_ADS_nadir)
    IF (associated(AMD%Met_MDS_off_nadir)) &
         call Delete_AMD_Met_MDS(AMD%Met_MDS_off_nadir)
    IF (associated(AMD%Met_MDS_nadir)) &
         call Delete_AMD_Met_MDS(AMD%Met_MDS_nadir)

    IF (associated(AMD%Geoloc_ADS_off_nadir))   deallocate(AMD%Geoloc_ADS_off_nadir)
    IF (associated(AMD%Geoloc_ADS_nadir    ))   deallocate(AMD%Geoloc_ADS_nadir)

    IF (associated(AMD%Met_MDS_off_nadir))      deallocate(AMD%Met_MDS_off_nadir)
    IF (associated(AMD%Met_MDS_nadir    ))      deallocate(AMD%Met_MDS_nadir)

    AMD%FH_is_available = .false.
    AMD%MPH_is_available = .false.
    AMD%SPH_is_available = .false.

  end subroutine Delete_AMD_DataStructure
    !  #]
  subroutine Print_AMD_DataStructure(AMD, error_flag)
    !  #[ ascii output to screen
    TYPE(AMD_DataType), intent(in)  :: AMD        ! input
    integer(i_),        intent(out) :: error_flag ! output

    ! DT: 31 Jan 2006
    !     This routine never called?
    !     No equivalent L1B routine?
    !     Is the equivalent L2B routine ever called?

    error_flag = no_error
    
    print *,"=============================="
    print *,"contents of AMD datastructure:"
    print *,"=============================="

    print *,"...%nr_of_model_levels = ",AMD%nr_of_model_levels

    print *,"...%FH_is_available    = ",AMD%FH_is_available 
    print *,"...%MPH_is_available   = ",AMD%MPH_is_available 
    print *,"...%SPH_is_available   = ",AMD%SPH_is_available 

    ! the 4 attached datasets

    print *,"...%Geoloc_ADS_off_nadir%..."
    call Print_AMD_Geoloc_ADS(AMD%Geoloc_ADS_off_nadir, error_flag)
    if (error_flag .ne. no_error) return

    print *,"...%Geoloc_ADS_nadir%..."
    call Print_AMD_Geoloc_ADS(AMD%Geoloc_ADS_nadir, error_flag)
    if (error_flag .ne. no_error) return

    print *,"...%Met_MDS_off_nadir%..."
    call Print_AMD_Met_MDS(AMD%Met_MDS_off_nadir, error_flag)
    if (error_flag .ne. no_error) return

    print *,"...%Met_MDS_nadir%..."
    call Print_AMD_Met_MDS(AMD%Met_MDS_nadir, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Print_AMD_DataStructure
    !  #]
  function GetByteSize_AMD_DataStructure(AMD) result(c_bytesize)
    !  #[
    TYPE(AMD_DataType), intent(in)  :: AMD        ! input
    integer(IntAl)                  :: c_bytesize ! result
    
    c_bytesize = 0
    if (associated(AMD%SPH)) then
       c_bytesize = c_bytesize + GetByteSize_MPH_KVT()
    endif
    if (associated(AMD%SPH)) then
       c_bytesize = c_bytesize + GetByteSize_AMD_SPH_KVT(AMD%SPH)
    end if
    if (associated(AMD%Geoloc_ADS_off_nadir)) then
       c_bytesize = c_bytesize + GetByteSize_AMD_Geoloc_ADS()
    end if
    if (associated(AMD%Geoloc_ADS_nadir)) then
       c_bytesize = c_bytesize + GetByteSize_AMD_Geoloc_ADS()
    end if
    if (associated(AMD%Met_MDS_off_nadir)) then
       c_bytesize = c_bytesize + &
            GetByteSize_AMD_Met_MDS(AMD%Met_MDS_off_nadir)
    end if
    if (associated(AMD%Met_MDS_nadir)) then
       c_bytesize = c_bytesize + &
            GetByteSize_AMD_Met_MDS(AMD%Met_MDS_nadir)
    end if

    ! typical size:
    ! fortran size = ... bytes
    ! c       size = ... bytes

  end function GetByteSize_AMD_DataStructure
    !  #]
  function GetByteSize_AMD_DataStructArray(Num_BRC,AMD) result(c_bytesize)
    !  #[
    integer(i4_),                             intent(in) :: Num_BRC ! input
    type(AMD_DataType), dimension(1:Num_BRC), intent(in) :: AMD     ! input
    integer(IntAl) :: c_bytesize ! result

    ! local variable
    integer :: iBRC
    
    ! the AMD datastructures do not all have the same, size. 
    ! The first one usually has SPH and MPH fields.
    ! To allow for further differences, and to keep it simple,
    ! use a loop to get the overal size
    c_bytesize = 0
    DO iBRC=1,Num_BRC
       c_bytesize = c_bytesize + GetByteSize_AMD_DataStructure(AMD(iBRC))
    END DO

    ! typical size:
    ! fortran size = ... bytes
    ! c       size = ... bytes

  end function GetByteSize_AMD_DataStructArray
    !  #]
  !---------------------------------------------
  subroutine Handle_AMDHeaders (AMD_Header, AMD, &
!             Num_BRC, &
             error_flag, &
!             POfilename, &
             Num_of_Model_Layers, &
             Num_Records_in_DS1, Num_Records_in_DS2, &
             Num_Avail_L1B_Obs, Num_Missing_L1B_Obs, &
             Num_Computed_Locations, &
             L1B, switch_init, switch_update)
  !  #[

  !  07-02-2005  P. Poli    Original code. This routine fills in the FH, MPH,
  !                         and SPH as the L2B processor makes it way through
  !                         the succesive BRCs.
  ! Note:
  ! (*) AMD_Header is the AMD datastructure which contains the Headers you want
  ! to modify.
  ! (*) AMD is the datastructure from which you want to extract the information
  ! to update the headers of AMD_Header.
  type(AMD_DataType),         intent(inout):: AMD_Header
  type(AMD_DataType),         intent(inout):: AMD
!  integer(i4_),               intent(in)   :: Num_BRC
  integer(i_),                intent(out)  :: error_flag
!  character(len=*),  optional,intent(in)   :: POfilename
  integer(IntAus),            intent(in)   :: Num_of_Model_Layers
  integer(IntAl),             intent(in)   :: Num_Records_in_DS1, Num_Records_in_DS2, &
                                              Num_Avail_L1B_Obs, Num_Missing_L1B_Obs, &
                                              Num_Computed_Locations
  type(L1B_DataType),optional,intent(in)   :: L1B
  logical,           optional,intent(in)   :: switch_init
  logical,           optional,intent(in)   :: switch_update

  ! local variables
  integer(i_)        :: AllocStatus
  TYPE(DateTimeType) :: datetime_0    ! struct(YYYY,MM,DD)
  TYPE(DateTimeType) :: DateTimeStart ! struct(YYYY,MM,DD)
  TYPE(DateTimeType) :: DateTimeStop  ! struct(YYYY,MM,DD)
  real(r8_)          :: timestep      ! in seconds
  logical            :: do_init, do_update

  ! remark: this one is set during do_init, and used during do_update
  !         so the save keyword is needed !!
!  integer(i_), save  :: N_meas

  ! used to fill the FH
  character(len=256) :: file_description, notes, file_class, file_type
  integer(i_)        :: file_version=1,which_system=running_at_LOCAL_MET_INST

  ! used to fill the MPH
  character(len=256) :: product
  character(len=1)   :: proc_stage
  character(len=256) :: proc_center
  logical            :: product_err
  integer(IntAd)     :: tot_size
  integer(IntAl)     :: sph_size
  integer(IntAl)     :: num_DSD
  integer(IntAl)     :: num_data_sets

  ! used to fill the SPH
  character(len=256) :: text
  integer(IntAl)     :: Num_Records_in_DS1_old, Num_Records_in_DS2_old, &
                        Num_Avail_L1B_Obs_old, Num_Missing_L1B_Obs_old, &
                        Num_Computed_Locations_old, &
                        Num_Records_in_DS1_update, Num_Records_in_DS2_update, &
                        Num_Avail_L1B_Obs_update, Num_Missing_L1B_Obs_update, &
                        Num_Computed_Locations_update
    
  ! init
  error_flag = no_error

  do_init=.false.
  IF (present(switch_init)) do_init=switch_init

  do_update=.false.
  IF (present(switch_update)) do_update=switch_update

  IF (do_init .and. do_update) THEN
     print *,'Handle_AMDHeaders: PROBLEM -- both switch_init and switch_update'
     print *,'Handle_AMDHeaders: are true.'
     error_flag = error_programming
     return
  ENDIF

  ! date used as example
  call SetDateTime(datetime_0,2004,12,01,00,00,00.0_r8_)

  !*** set the Fixed Header ***
  IF (do_init) THEN
     IF (associated(AMD_Header%FH)) THEN
        print *,"AMD_Header%FH seems already associated !!!"
        print *,"programming error ...."
        error_flag = error_programming
        return
     END IF
     allocate(AMD_Header%FH,STAT=AllocStatus)
     IF (AllocStatus.ne. 0_i_) THEN
        print *,"Allocation problem in: Handle_AMDHeaders"
        error_flag = error_allocate
        return
     END IF
     call Init_FH(AMD_Header%FH, error_flag)
     IF (error_flag .ne. no_error) return

! if no L1B datastructure is available, set dummy date/date/timestep
!        ! TO CHANGE LATER.
     print *,'Handle_AMDHeaders: no L1B datastructure in memory ->'
     print *,'Handle_AMDHeaders: setting dummy date, time, and timestep in FH'
     ! Validity period from prototype ascii met data
     timestep = 1800. ! seconds
     DateTimeStart = datetime_0
     DateTimeStop  = DateTimeStart
     call IncrementDateTime(DateTimeStop,timestep)

! some test prints
!call PrintDateTime(datetime)
!DateTimeString = Construct_KVT_DateTime(datetime)
!print *,"datetime:KVT formatted="//trim(DateTimeString)


     file_description = "Aux Met Data Product"
     notes            = "Room for some"//newline//"additional remarks"
     file_class       = "TEST"
     file_type        = file_type_AMD
     call Fill_FH_items(AMD_Header%FH, DateTimeStart, DateTimeStop, &
          file_description, notes, file_class, file_type, file_version, &
          which_system, error_flag)
     IF (error_flag .ne. no_error) return
     print *,'Handle_AMDHeaders: Filled FH'
  ENDIF ! do_init on FH

  !*** set the Main Product Header ***
  IF (do_init) THEN
     IF (associated(AMD_Header%MPH)) THEN
        print *,"AMD_Header%MPH seems already associated !!!"
        print *,"programming error ...."
        error_flag = error_programming
        return
     END IF
     allocate(AMD_Header%MPH,STAT=AllocStatus)
     IF (AllocStatus .ne. 0) THEN
        print *,"Allocation problem in: Handle_AMDHeaders"
        error_flag = error_allocate
        return
     END IF
     call Init_MPH(AMD_Header%MPH, error_flag)
     IF (error_flag .ne. no_error) return
     IF (present(L1B)) THEN
        call Fill_L2B_MPH_From_L1B_MPH(L1B%MPH,AMD_Header%MPH,error_flag)
        IF (error_flag .ne. no_error) return
     ELSE
        print *,'Handle_AMDHeaders: no L1B datastructure in memory ->'
        print *,'Handle_AMDHeaders: information missing in AMD MPH.'
     ENDIF

     product       = AMD_Header%FH%File_Name
     proc_stage = "T"  ! to be moved into ?? L2B_Proc_Settings.F90 ??
     ! proc_stage might be: N (near-real-time), R (reprocessing) or T (test)
     proc_center   = "L2_MF" ! to be moved into ?? L2B_Proc_Settings.F90 ??
     product_err   = .false. ! assume no errors are reported
     tot_size      = 0_IntAd ! to be filled later
     sph_size      = 1778_IntAl ! GetByteSize_AMD_SPH_KVT() ! to be implemented
     num_DSD       = 4_IntAl ! a constant for the AMD file type
     num_data_sets = 4_IntAl ! a constant for the AMD file type

     ! proc_stage might be: N (near-real-time), R (reprocessing) or T (test)
     call Fill_MPH_items(AMD_Header%MPH, product, proc_stage, proc_center, &
          product_err, tot_size, sph_size, num_DSD, num_data_sets, error_flag)
     IF (error_flag .ne. no_error) return
     print *,'Handle_AMDHeaders: Filled MPH'
  ENDIF ! do_init on MPH

  !*** set the Specific Product Header ***
  IF (do_init) THEN
     IF (associated(AMD_Header%SPH)) THEN
        print *,"AMD_Header%SPH seems already associated !!!"
        print *,"programming error ...."
        error_flag = error_programming
        return
     END IF
     allocate(AMD_Header%SPH,STAT=AllocStatus)
     IF (AllocStatus .ne. 0) THEN
        print *,"Allocation problem in: Handle_AMDHeaders"
        error_flag = error_allocate
        return
     END IF
     call Init_L2B_AMD_SPH(AMD_Header%SPH, error_flag)
     IF (error_flag .ne. no_error) return

     call Fill_L2B_AMD_SPH_items(AMD_Header%SPH, &
             error_flag, &
             SPH_Descriptor="AEOLUS_AMD_SPECIFIC_HEADER", &
             Ref_NWP_Suite="CY31R1_hlosdir_reint", &
             Fcst_Initial_Time=DateTimeStart, &
             Model_Timestep=982_IntAl, Model_Grid_Type="GF", &
             Model_Resol_Par1=358_IntAs, Model_Resol_Par2=24_IntAs, &
             Num_of_Model_Layers=Num_of_Model_Layers, &
             Num_Records_in_DS1=Num_Records_in_DS1, &
             Num_Records_in_DS2=Num_Records_in_DS2, &
             Num_Avail_L1B_Obs=Num_Avail_L1B_Obs, &
             Num_Missing_L1B_Obs=Num_Missing_L1B_Obs, &
             Num_Computed_Locations=Num_Computed_Locations)
     IF (error_flag .ne. no_error) return
     print *,"Handle_AMDHeaders: Filled SPH"
  ENDIF ! do_init on SPH

  IF (do_update) THEN
        text(:)=' '
        text=AMD_Header%SPH%Num_Records_in_DS1
        call GetIntAl(text,Num_Records_in_DS1_old,error_flag)
        Num_Records_in_DS1_update=Num_Records_in_DS1_old + &
                                & Num_Records_in_DS1
                                
        text(:)=' '
        text=AMD_Header%SPH%Num_Records_in_DS2
        call GetIntAl(text,Num_Records_in_DS2_old,error_flag)
        Num_Records_in_DS2_update=Num_Records_in_DS2_old + &
                                & Num_Records_in_DS2
                                
        text(:)=' '
        text=AMD_Header%SPH%Num_Avail_L1B_Obs
        call GetIntAl(text,Num_Avail_L1B_Obs_old,error_flag)
        Num_Avail_L1B_Obs_update=Num_Avail_L1B_Obs_old + &
                               & Num_Avail_L1B_Obs
                               
        text(:)=' '
        text=AMD_Header%SPH%Num_Missing_L1B_Obs
        call GetIntAl(text,Num_Missing_L1B_Obs_old,error_flag)
        Num_Missing_L1B_Obs_update=Num_Missing_L1B_Obs_old + &
                               & Num_Missing_L1B_Obs

        text(:)=' '
        text=AMD_Header%SPH%Num_Computed_Locations
        call GetIntAl(text,Num_Computed_Locations_old,error_flag)
        Num_Computed_Locations_update=Num_Computed_Locations_old + &
                               & Num_Computed_Locations
        
        call Fill_L2B_AMD_SPH_items(AMD_Header%SPH, &
             error_flag, &
             Num_Records_in_DS1=Num_Records_in_DS1_update, &
             Num_Records_in_DS2=Num_Records_in_DS2_update, &
             Num_Avail_L1B_Obs=Num_Avail_L1B_Obs_update, &
             Num_Missing_L1B_Obs=Num_Missing_L1B_Obs_update, &
             Num_Computed_Locations=Num_Computed_Locations_update)
     IF (error_flag .ne. no_error) return
     print *,"Handle_AMDHeaders: Updated SPH"
  ENDIF ! do_update on SPH

  end subroutine Handle_AMDHeaders
  !  #]
  !---------------------------------------------

end module AMD_DataStructure
