program ConvertKnmiAscToAMD
  !  #[ Documentation
  !     a program convert meteo files in KNMI ASCII format
  !     to Earth Explorer format, suitable for input for the L2BP software
  !
  !  written by: J. de Kloe (KNMI)
  !  created:    02-Aug-2006
  !
  !  Modifications:
  !  02-Aug-2006  J. de Kloe  first try, based on the code previously 
  !                           available in: TestWriteAMDdata.F90
  !  19-Oct-2007  P. Poli     split AMD_DataType in two parts:
  !                           AMD_HDR_DataType and AMD_BRC_DataType
  !  17-Jan-2008  J. de Kloe  removed a last few 64bit incompatibilities
  !  22-Feb-2008  J. de Kloe  added FillNadir/FillOffNadir flags
  !  12-Mar-2008  J. de Kloe  adapted to changed interface of DirectBinaryIO
  !  07-Apr-2008  J. de Kloe  added a commandline option to enable forcing
  !                           the T-profile to a given value
  !  03-Aug-2009  J. de Kloe  implemented profilelist/pl option
  !  23-Feb-2012  J. de Kloe  adapt to interface changes
  !  27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  !  04-Nov-2014  J. de Kloe  adapt to new baseline field in mph
  !  03-Jun-2015  J. de Kloe  adapt no changes in init routines
  !  03-Sep-2015  J. de Kloe  add some REALACC tags
  !  17-Aug-2016  M. Rennie   Options to add T and p bias to AUX_MET data
  !
  !  #]
  !  #[ Modules used

  ! define a module to read ascii met data into a profile_type
  USE AuxiliaryModule, only: InitAuxiliaryModule, &
       profile_type, GetAuxiliaryDataKnmi, &
       RawProfile_to_AMD_DataStructure, &
       DeallocAuxiliaryData

  USE EE_CFI_Datatypes, only: IntAus, IntAl, FAdoxy, &
       DateTimeType, InitDateTime, missing_indicator_IntAl, &
       FAdoxy_to_IntAl, SetDateTime

  ! define a module to hold the AMD_DataStructure
  USE AMD_DataStructure, only: AMD_HDR_DataType, AMD_BRC_DataType, &
                               Init_AMD_HDR_DataStructure, &
                               Init_AMD_BRC_DataStructure, &
                               Delete_AMD_HDR_DataStructure,&
                               Delete_AMD_BRC_DataStructure,&
                               Print_AMD_HDR_DataStructure, &
                               Print_AMD_BRC_DataStructure, &
                               Handle_AMDHeaders
  USE AMD_Geoloc_ADS,   only: Init_AMD_Geoloc_ADS
  USE AMD_Met_MDS,      only: Init_AMD_Met_MDS
  USE WriteAMDdata,     only: InitWriteAMDfileModule, WriteAMDfile
  USE MainProductHeader, only: maxlen_Baseline

  ! support modules
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE ErrorHandler, only: no_error, error_cmdline_options, &
       request_program_to_stop, error_allocate, error_reading_file
  USE Logging, only: program_abort
  USE LunManager, only: get_lun, free_lun, get_filename
  !  #]
  !  #[ local variables and parameters

  implicit none

  integer            :: error_flag, num_profiles, num_profiles_to_skip
  integer            :: nr_of_arguments, current_argument_nr
  integer            :: num_knmi_profiles, num_profiles_to_convert
  integer            :: i, prof_start, prof_end, p, AllocStatus
  integer            :: nlevels_nadir, nlevels_offnadir
  integer            :: num_profiles_nadir, num_profiles_offnadir
  integer            :: AllocStat, profile_list_size
  integer, dimension(:), pointer :: profile_index
  character(len=256) :: current_argument, txt_count
  character(len=256) :: txt_temperature
  character(len=256) :: txt_profile_index
  character(len=256) :: knmi_file ! filename to read aux data from
  character(len=256) :: geoloc_file ! filename to read geoloc from
  TYPE(profile_type), dimension(:), pointer :: profiles
  TYPE(AMD_HDR_DataType)                            :: AMD_Headers
  TYPE(AMD_BRC_DataType), dimension(:), allocatable :: AMD
  logical            :: fill_off_nadir_flag
  logical            :: FillNadir, FillOffNadir
  logical            :: ForceTemperature
  logical            :: BiasProfiles_T, BiasProfiles_P
  integer            :: lev
  logical            :: UseProfileList
  real(FAdoxy)       :: Temperature
  real(FAdoxy)       :: T_bias, P_bias
  character(len=maxlen_Baseline) :: Baseline
  integer            :: gfd
  type(DateTimeType) :: DateTime ! UTC
  integer(IntAl)     :: lat      ! [10^-6 degN]
  integer(IntAl)     :: lon      ! [10^-6 degE]
 !  #]
  !  #[ program code

  print *,"starting ConvertKnmiAscToAMD"

  !*** initialisations ***
  error_flag = no_error
  nullify(profiles)
  nullify(profile_index)
  FillNadir    = .true.
  FillOffNadir = .true.
  ForceTemperature = .false.
  Temperature      = 0._FAdoxy ! [K]
  BiasProfiles_T = .false.
  BiasProfiles_P = .false.
  T_bias = 2.0_FAdoxy  ! [K]
  P_bias = 1.02_FAdoxy  ! factor 
  UseProfileList   = .false.
  Baseline         = '0001'
  
  call InitWriteAMDfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWriteAMDfileModule()")

  call InitAuxiliaryModule(error_flag=error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitAuxiliaryModule")

  ! set defaults to be used when no command line option is used to change it
  knmi_file    = "knmi_file.asc"
  num_profiles = 1
  num_profiles_to_skip = 0
  geoloc_file(:)   = ' '

  ! handle commandline arguments
  nr_of_arguments = iargc_aeolus()
  current_argument_nr = 0
  argloop: DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments
     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     SELECT CASE (trim(current_argument))
     CASE("-f","--file")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"filename is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,knmi_file)
        print *,'setting input file to: '//trim(knmi_file)
         !  #]
     CASE("-np","--numprofiles")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"count is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_count)
        read(txt_count,"(i6)",err=998) num_profiles

        print *,'setting num_profiles to: ',num_profiles
         !  #]
     CASE("-ns","--numprofilestoskip")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"count is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_count)
        read(txt_count,"(i6)",err=998) num_profiles_to_skip

        print *,'setting num_profiles_to_skip to: ',num_profiles_to_skip
         !  #]
     CASE("-on","--onlynadir")
        !  #[
        print *,'Only filling nadir profiles'
        FillNadir    = .true.
        FillOffNadir = .false.
         !  #]
     CASE("-oo","--onlyoffnadir")
        !  #[
        print *,'Only filling offnadir profiles'
        FillNadir    = .false.
        FillOffNadir = .true.
         !  #]
     CASE("-fb","--fillboth")
        !  #[
        print *,'Filling both nadir and offnadir profiles'
        FillNadir    = .true.
        FillOffNadir = .true.
         !  #]
     CASE("-t","--temperature")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"temperature (in [K]) is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_temperature)
        read(txt_temperature,"(f10.3)",err=998) Temperature
        ForceTemperature = .true.
        print *,'setting switch ForceTemperature; using T= ',Temperature
         !  #]
     CASE("-bT","--bias_temperature")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"temperature bias (in [K]) is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_temperature)
        read(txt_temperature,"(f10.3)",err=998) T_bias
        BiasProfiles_T = .true.
        print *,'setting switch BiasProfiles_T; using T_bias= ',T_bias
         !  #]
     CASE("-bp","--bias_pressure")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"temperature pressure fraction is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_temperature)
        read(txt_temperature,"(f10.3)",err=998) P_bias
        BiasProfiles_P = .true.
        print *,'setting switch BiasProfiles_P; using P_bias= ',P_bias
         !  #]
     CASE("-pl","--profilelist")
        !  #[

        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"count is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_count)
        read(txt_count,"(i6)",err=998) profile_list_size

        allocate(profile_index(profile_list_size),&
                 stat=AllocStat)
        if (AllocStat .ne. 0) &
             call program_abort(error_allocate,"Allocation problem during "//&
                                "commandline Handling")

        do i=1,profile_list_size
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"============================================"
              print *,"profile index is missing after "//&
                   trim(current_argument)//" option !!!"
              print *,"============================================"
              goto 999
           END IF
           call getarg_aeolus(current_argument_nr,txt_profile_index)
           read(txt_profile_index,"(i6)",err=997) profile_index(i)
        end do

        UseProfileList = .true.
        print *,'setting profile list to: ',profile_index

         !  #]
     CASE("-ig","--insertgeolocation")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"a geoloc. filename is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,geoloc_file)
        print *,'Using geoloc_file = ',geoloc_file
         !  #]
     CASE("-h","--help")
        !  #[
        CALL Print_Usage
        call program_abort(request_program_to_stop,"ConvertKnmiAscToAMD")
        !  #]
     CASE DEFAULT
        !  #[

        print *,"============================================"
        print *,"unrecognised commandline option: ",trim(current_argument)
        IF (current_argument(1:1) .ne. '-') THEN
           print *,"This argument does not start with: -"
           print *,"Maybe you forgot the - character to indicate that this"
           print *,"is an option, or maybe you supplied the wrong number"
           print *,"of items to an option."
        END IF
        print *,"============================================"
        goto 999

        !  #]
     END SELECT
     !  #]
  END DO argloop
  
  ! read all data from the ascii input file
  call GetAuxiliaryDataKnmi(knmi_file,                   & ! input
                            num_knmi_profiles, profiles, & ! output
                            error_flag)
  IF (error_flag .ne. no_error) THEN
     print *,"GetAuxiliaryDataKnmi failed"
     call program_abort(error_flag,"GetAuxiliaryDataKnmi")
  END IF

  print *,"input file contained: ",num_knmi_profiles," profiles"

  if (UseProfileList) then
     ! some sanity checks
     if (minval(profile_index) .lt. 1) then
        print *,"illegal value for profile index: ",minval(profile_index)
        call program_abort(error_cmdline_options,"ConvertKnmiAscToAMD")
     end if
     
     num_profiles_to_convert = profile_list_size
     print *,"-------------------------------------"
     print *,"Converting profiles as specified by this list"
     print *,profile_index
     print *,"Converting ",num_profiles_to_convert," profiles"
     print *,"-------------------------------------"
  else
     ! some sanity checks
     if (num_profiles .lt. 1) then
        print *,"illegal value for num_profiles: ",num_profiles
        call program_abort(error_cmdline_options,"ConvertKnmiAscToAMD")
     end if
     if (num_profiles_to_skip .lt. 0) then
        print *,"illegal value for num_profiles_to_skip: ",num_profiles_to_skip
        call program_abort(error_cmdline_options,"ConvertKnmiAscToAMD")
     end if
     
     prof_start = num_profiles_to_skip+1
     prof_end   = num_profiles_to_skip+num_profiles
     ! sanity check
     if (prof_start .gt. num_knmi_profiles) then
        print *,"ERROR: the input file contains not enough profiles."
        print *,"when you skip ",num_profiles_to_skip,&
             " profiles, none are left"
        print *,"please change the input settings..."
        call program_abort(request_program_to_stop,"ConvertKnmiAscToAmd")
     end if
     if (prof_end   .gt. num_knmi_profiles) prof_end = num_knmi_profiles
     num_profiles_to_convert = prof_end-prof_start+1

     print *,"-------------------------------------"
     print *,"using input file:  ",trim(knmi_file)
     print *,"trying to convert: ",num_profiles," profiles"
     print *,"skipping:          ",num_profiles_to_skip,&
             " before starting the conversion"
     print *,"Converting ",num_profiles_to_convert," profiles"
     print *,"numbered ",prof_start," upto ",prof_end
     print *,"-------------------------------------"
  end if

  allocate(AMD(num_profiles_to_convert),stat=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"ConvertKnmiAscToAmd")

  if (trim(geoloc_file) .ne. '') call open_geoloc_file(geoloc_file, gfd)
  
  do i=1,num_profiles_to_convert

     if (UseProfileList) then
        p=profile_index(i)
     else
        p=prof_start+i-1
     end if
     print *,"ConvertKnmiAscToAmd: "//&
          "copying KNMI profile ",p," to AMD profile ",i

     call Init_AMD_BRC_DataStructure(AMD(i), profiles(1)%nlevels, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Init_AMD_BRC_DataStructure")

     ! note that the amd_geoloc_ads has to be initialised for both
     ! nadir and off-nadir, even if you just use one of them.
     ! The not used one will just contain missing values.
     call Init_AMD_Geoloc_ADS(AMD(i)%Geoloc_ADS_off_nadir)
     call Init_AMD_Geoloc_ADS(AMD(i)%Geoloc_ADS_nadir)

     ! note that the amd_met_ads has to be initialised for both
     ! nadir and off-nadir, even if you just use one of them.
     ! The not used one will just contain missing values for the
     ! surface elements, and a nullified pointer to the list of layers.

     nlevels_nadir = 0
     if (FillNadir) nlevels_nadir = profiles(1)%nlevels

     call Init_AMD_Met_MDS(AMD(i)%Met_MDS_nadir, &
                           nlevels_nadir, error_flag)
     if (error_flag .ne. no_error) &
          call Program_Abort(error_flag,"Init_AMD_Met_MDS")

     nlevels_offnadir = 0
     if (FillOffNadir) nlevels_offnadir = profiles(1)%nlevels

     call Init_AMD_Met_MDS(AMD(i)%Met_MDS_off_nadir, &
                           nlevels_offnadir, error_flag)
     if (error_flag .ne. no_error) &
          call Program_Abort(error_flag,"Init_AMD_Met_MDS")

     if (ForceTemperature) then
        ! Force the temperature profile to a given value
        ! (usefull for testing with the E2S!)
        profiles(p)%T_nom(:) = temperature
     end if

     if (BiasProfiles_T) then
       ! Add temperature bias to the profiles
       ! For CoP testing purposes
       print *, 'profiles(p)%T_nom(1:10) before bias:',profiles(p)%T_nom(1:10)
       profiles(p)%T_nom(:) = profiles(p)%T_nom(:) + T_bias  ! add temp. bias [K]
       print *, 'profiles(p)%T_nom(1:10) after bias:',profiles(p)%T_nom(1:10)
     end if


     if (BiasProfiles_P) then
       ! Add pressure bias to the profiles
       ! For CoP testing purposes

       print *, 'profiles(p)%P_nom(1:10) before bias:',profiles(p)%P_nom(1:10)

       do lev=1, profiles(p)%nlevels
         if ((P_bias * profiles(p)%P_nom(lev)) <  1.0E38_FAdoxy) then
           profiles(p)%P_nom(lev) = P_bias * profiles(p)%P_nom(lev)  ! add fractional bias in pressure       
         end if
       end do
       print *, 'profiles(p)%P_nom(1:10) after bias:',profiles(p)%P_nom(1:10)
     end if

     !call Print_AMD_DataStructure(AMD(i), error_flag)

     ! Transfer from raw profiles to AMD_DataStructure
     if (FillOffNadir) then
        fill_off_nadir_flag=.true.
        call RawProfile_to_AMD_DataStructure(fill_off_nadir_flag,profiles(p),&
                                             AMD(i),error_flag)

        ! optional: insert geolocation from external file
        if (trim(geoloc_file) .ne. '') then
           call get_next_geolocation(gfd,DateTime, lat, lon)
           AMD(i)%Geoloc_ADS_off_nadir%DateTime  = DateTime
           AMD(i)%Geoloc_ADS_off_nadir%Latitude  = lat
           AMD(i)%Geoloc_ADS_off_nadir%Longitude = lon
        end if
     
     end if
     if (FillNadir) then
        fill_off_nadir_flag=.false.
        call RawProfile_to_AMD_DataStructure(fill_off_nadir_flag,profiles(p),&
                                             AMD(i),error_flag)

        ! optional: insert geolocation from external file
        if (trim(geoloc_file) .ne. '') then
           call get_next_geolocation(gfd,DateTime, lat, lon)
           AMD(i)%Geoloc_ADS_nadir%DateTime  = DateTime
           AMD(i)%Geoloc_ADS_nadir%Latitude  = lat
           AMD(i)%Geoloc_ADS_nadir%Longitude = lon
        end if

     end if

     ! Additional prints for debugging

     !print *,"Post-conversion result:"
     !call Print_AMD_BRC_DataStructure(AMD(i), error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Print_AMD_BRC_DataStructure")
     !call Print_AMD_HDR_DataStructure(AMD(i), error_flag)
     !IF (error_flag .ne. no_error) &
     !     call program_abort(error_flag,"Print_AMD_HDR_DataStructure")

  end do

  if (trim(geoloc_file) .ne. '') call close_geoloc_file(gfd)
  
  ! Handle Headers
  print *,'ConvertKnmiAscToAmd: initializing AMD_Headers'
  call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_HDR_DataStructure")

  ! there is no need to call this routine twice !
  !call InitWriteAMDfileModule(error_flag)
  !IF (error_flag .ne. no_error) &
  !     & call program_abort(error_flag,"InitWriteAMDfile")

  num_profiles_nadir = 0
  if (FillNadir) num_profiles_nadir = num_profiles_to_convert
  num_profiles_offnadir = 0
  if (FillOffNadir) num_profiles_offnadir = num_profiles_to_convert

  call Handle_AMDHeaders(AMD_Headers, &
!       AMD(1), &
       error_flag, &
       Baseline, &
       int(profiles(1)%nlevels,IntAus),    & ! Num_of_Model_Layers
       int(num_profiles_offnadir,IntAl),   & ! Num_Records_in_DS1 (offnadir)
       int(num_profiles_nadir,IntAl),      & ! Num_Records_in_DS2 (nadir)
       int(num_profiles_to_convert,IntAl), & ! Num_Avail_L1B_Obs
       0_IntAl,                            & ! Num_Missing_L1B_Obs
       int(num_profiles_to_convert,IntAl), & ! Num_Computed_Locations
       switch_init=.true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Handle_AMDHeaders")
  print *,'ConvertKnmiAscToAmd: initialized AMD_Headers'

  ! Write AMD DataStructure to EE file
  print *,'ConvertKnmiAscToAmd: calling WriteAMDfile'
  call WriteAMDfile(num_profiles_to_convert, AMD_Headers, AMD, error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteAMDfile")

  ! clean the used memory
  DO i=1,size(AMD)
     call Delete_AMD_BRC_DataStructure(AMD(i))
  END DO
  deallocate(AMD)
  call Delete_AMD_HDR_DataStructure(AMD_Headers)

  call DeallocAuxiliaryData(profiles) 

  if (associated(profile_index)) deallocate(profile_index)

  !  #]
  !  #[ Error handlers

  goto 111

997 print *,"ERROR: could not convert profile_index: "//trim(txt_profile_index)
  print *,"given as commandline argument for option "//trim(current_argument)
  print *,"to an integer ..."
  call program_abort(error_cmdline_options,"ConvertKnmiAscToAMD")

998 print *,"ERROR: could not convert count: "//trim(txt_count)
  print *,"given as commandline argument for option "//trim(current_argument)
  print *,"to an integer ..."
  call program_abort(error_cmdline_options,"ConvertKnmiAscToAMD")

  ! error handler for commandline handling problems
999 CALL Print_Usage
  !call program_abort(error_cmdline_options,"ConvertKnmiAscToAMD")

111 continue
  print *,"done"
  ! the end

  !  #]
contains
  !---------------
  subroutine open_geoloc_file(geoloc_file, gfd)
    !  #[ open the geoloc file
    character(len=*), intent(in) :: geoloc_file
    integer, intent(out) :: gfd

    gfd = get_lun()
    open(unit=gfd,file=geoloc_file,status='old',action='read',&
         form='FORMATTED',err=996)
    return
    
996 print *,"ERROR: could not open the geolocation data file: "//&
         trim(geoloc_file)
    call program_abort(error_reading_file,"open_geoloc_file")
     
  end subroutine open_geoloc_file
    !  #]
  subroutine close_geoloc_file(gfd)
    !  #[ close the geoloc file
    integer, intent(in) :: gfd
    
    close(unit=gfd)
    call free_lun(gfd)
    
  end subroutine close_geoloc_file
    !  #]
  subroutine get_next_geolocation(gfd, DateTime, lat, lon)
    !  #[ read 1 line of data from the geoloc file
    integer, intent(in) :: gfd
    type(DateTimeType), intent(out) :: DateTime ! UTC
    integer(IntAl),     intent(out) :: lat      ! [10^-6 degN]
    integer(IntAl),     intent(out) :: lon      ! [10^-6 degE]

    ! local variables
    integer :: n, ios
    character(len=256) :: line ! line of geoloc data
    character(len=4)   :: year_txt
    character(len=2)   :: month_txt, day_txt, hour_txt, minute_txt
    character(len=9)   :: second_txt
    real(FAdoxy)       :: latr8, lonr8, second
    integer :: year, month, day, hour, minute
    
    call InitDateTime(DateTime)
    lat = missing_indicator_IntAl
    lon = missing_indicator_IntAl
    
    line(:) = ' '
    line = '#'
    do while(line(1:1) .eq. '#')
       read(gfd,'(a)',iostat=ios) line
       if (ios .ne. 0) goto 995
    end do
    print *,'GEOLOC LINE: ['//trim(line)//']'
       
    ! line format is for the geoloc_file is:
    ! # DateTime                  Latitude [deg]  Longitude [deg]
    ! 2016-08-23T17:23:49.000000  20.0            354.2
    year_txt   = line(1:4)
    month_txt  = line(6:7)
    day_txt    = line(9:10)
    hour_txt   = line(12:13)
    minute_txt = line(15:16)
    second_txt = line(18:26)
    n = len_trim(line)
    print *,'n=',n
    read(line(27:n),*) latr8, lonr8
    print *,'year_txt  =['//trim(year_txt)//']'
    print *,'month_txt =['//trim(month_txt)//']'
    print *,'day_txt   =['//trim(day_txt)//']'
    print *,'hour_txt  =['//trim(hour_txt)//']'
    print *,'minute_txt=['//trim(minute_txt)//']'
    print *,'second_txt=['//trim(second_txt)//']'
    print *,"REALACC(12)"
    print *,'latr8 = ', latr8
    print *,'lonr8 = ', lonr8
    print *,"ENDREALACC"

    read(year_txt,  *,iostat=ios) year
    if (ios .ne. 0) goto 996
    read(month_txt, *,iostat=ios) month
    if (ios .ne. 0) goto 996
    read(day_txt,   *,iostat=ios) day
    if (ios .ne. 0) goto 996
    read(hour_txt,  *,iostat=ios) hour
    if (ios .ne. 0) goto 996
    read(minute_txt,*,iostat=ios) minute
    if (ios .ne. 0) goto 996
    read(second_txt,*,iostat=ios) second
    if (ios .ne. 0) goto 996

    print *,"REALACC(12)"
    print *,'year, month, day = ', year, month, day
    print *,'hour, minute, second = ', hour, minute, second
    print *,"ENDREALACC"

    call SetDateTime(DateTime,year,month,day,hour,minute,second)
    
    lat = FAdoxy_to_IntAl(latr8,1.e6_FAdoxy)
    lon = FAdoxy_to_IntAl(lonr8,1.e6_FAdoxy)
    print *,'lat = ', lat,' lon = ', lon
    
    return
    
995 geoloc_file = get_filename(gfd)
    print *,"ERROR: could not read enough geolocation data from file: "//&
         trim(geoloc_file)
    print *,"maybe it is too short?"
    call program_abort(error_reading_file,"get_next_geolocation")

996 print *,"ERROR: could not parse line: ["//trim(line)//"]"
  call program_abort(error_cmdline_options,"get_next_geolocation")
  
  end subroutine get_next_geolocation
    !  #]
  subroutine Print_Usage
    !  #[
    print *,""
    print *,"Possible commandline options for the ConvertKnmiAscToAMD"
    print *,"conversion tool are:"
    print *,""
    print *,"ConvertKnmiAscToAMD"
    print *,"   [-f/--file <KnmiAsciiFileName.asc> (default:knmi_file.asc)]"
    print *,"   [-np/--numprofiles       <count> ]"
    print *,"   [-ns/--numprofilestoskip <count> ]"
    print *,"   [-on/--onlynadir   ]"
    print *,"   [-oo/--onlyoffnadir]"
    print *,"   [-fb/--fillboth    ]"
    print *,"   [-t/--temperature <T [K]>]"
    print *,"   [-bT/--bias_temperature <T [K]>]"
    print *,"   [-bp/--bias_pressure <factor>]"
    print *,"   [-pl/--profilelist <count> prof1 prof2 ... profx]"
    print *,"   [-ig/--insertgeolocation <geoloc_ascii.txt>]"
    print *,"   [-h/--help         ]"
  end subroutine Print_Usage
    !  #]
  !---------------
end program ConvertKnmiAscToAMD
