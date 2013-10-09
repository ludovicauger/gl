!>
!! @file rc2conrad.F90
!! @author Tomislav Kovacic  <kovacic@cirus.dhz.hr>
!! @written after modile proradxml2conrad.F90 
!! @date Wed Jun 8 10:20:00 2011
!! 
!! @brief Routines for converting rc types to conrad types
!! 
!! 
!! @verbatim
!! Changelog
!! 2011-06-08 Initial (Tomislav Kovacic)
!! @endverbatim
!! 
!! 
!<
module RC_2conrad

  ! conrad stuff
  use conrad_types,only:conrad_cartesian_meta,conrad_flags
  use conrad_kinds
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2 , &
       & CONRAD_DATATYPE_VR, CONRAD_DATATYPE_DBZ
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs

  use conrad_statuscodes        ! utilize same status codes as conrad
             
  implicit none
  save
  private

  public:: rc2conrad , rcCartZ2conradCartZ , read_rc

  character(len=20),parameter::modname="rc2conrad"
  integer,public::p2cverbosity = INFO

  !> workaround for missing towerheight values. [m]
  real,parameter::TOWERHEIGHT = 20. 

  real(kindOfReal),parameter::kilo=1000.0

  interface rc2conrad
     module procedure rcCartZ2conradCartZ, read_rc
  end interface


contains

  subroutine rcCartZ2conradCartZ(conrad, data_type, status)
      type(conrad_cartesian_meta),intent(out) ::conrad
      integer,optional,intent(out)::status    !< return value
      integer :: data_type
      integer::iret             !< allocation return value
      integer::nrcslices    !< number of rc slices
      integer::islice           !< slice iterator
      character(len=24),parameter::subname = "rcCartZ2conradCartZ"

      integer::dopplermode

integer n_is_data;

! >>> LACE 
   integer, parameter :: int_nunit=1000
   integer, parameter :: rel_nunit=1001
   integer, parameter :: data_unit=1002
   integer, parameter :: char_unit=1003

   integer            ::  rec_length

   integer            ::  int_recno  =1
   integer            ::  rel_recno  =1
   integer            ::  data_recno =1
   integer            ::  char_recno =1

   integer            :: slice_i, flags_i


    integer(kind=kindOfInt) :: wmoid
    integer(kind=kindOfInt) :: ryear
    integer(kind=kindOfInt) :: rmonth
    integer(kind=kindOfInt) :: rday
    integer(kind=kindOfInt) :: rhour
    integer(kind=kindOfInt) :: rminute
    integer(kind=kindOfInt) :: rsecond

    character (len=3) type_name
    character (len=100) filename
    LOGICAL :: file_exists

    call read_rc(iret)
    if(iret /= 0) then
      if(present(status)) then
        status = iret
        return
      endif
    endif


  if (data_type == 1 ) then
  type_name = "DBZ"
  else if (data_type == 2 ) then
  type_name = "VEL"
  else
  goto 100
  endif
  
  file_exists = .TRUE.
  rec_length=charLen + 1
  filename="conrad_c.out"
  filename= trim(filename)//type_name
  if (data_type == 1 ) then
  INQUIRE(FILE="input.txt", EXIST=file_exists) 
  endif
  if (.not.file_exists ) then
  filename="conrad_c.out"
  filename= trim(filename)//"DBZ"
  endif

  open (unit=char_unit, access="direct", recl=rec_length, file=filename, action="read", STATUS='OLD',err =100)

  rec_length=4
  filename="conrad_i.out"
  if (.not.file_exists ) then
  filename= trim(filename)//"DBZ"
  else
  filename= trim(filename)//type_name
  endif
  open (unit=int_nunit, access="direct", recl=rec_length, file=filename, action="read", STATUS='OLD',err =100)

  rec_length=8
  filename="conrad_r.out"
  if (.not.file_exists ) then
  filename= trim(filename)//"DBZ"
  else
  filename= trim(filename)//type_name
  endif
  open (unit=rel_nunit, access="direct", recl=rec_length, file=filename, action="read", STATUS='OLD',err =100)

  rec_length=4*512*512
  filename="conrad_d.out"
  if (.not.file_exists ) then
  filename= trim(filename)//"DBZ"
  else
  filename= trim(filename)//type_name
  endif
write(*,*)"rec_length : ",rec_length
  open (unit=data_unit, access="direct", recl=rec_length, file=filename, action="read", STATUS='OLD',err =100)


!     LACE<<<

  char_recno = 1
  read(char_unit,rec=char_recno) conrad%radarinfo%sitename
  char_recno = char_recno + 1

      
  int_recno=1
  read(int_nunit,rec=int_recno)conrad%radarinfo%wmoid
  int_recno=int_recno+1

!  --- Start time
  read(int_nunit,rec=int_recno) ryear
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rmonth
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rday
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rhour
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rminute
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rsecond
  int_recno=int_recno+1

  conrad%cartesian%scan_start_epoch                =&
         &datetimeToEpochSecs(&
         & ryear,&
         & rmonth,&
         & rday,&
         & rhour,&
         & rminute,&
         &0)
   write (*,*) "conrad%cartesian%scan_start_epoch: ", conrad%cartesian%scan_start_epoch

      conrad%file_epoch    =conrad%cartesian%scan_start_epoch
      conrad%product_epoch =conrad%cartesian%scan_start_epoch
!  --- End time
  read(int_nunit,rec=int_recno) ryear
  write (*,*) ryear
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rmonth
  write (*,*) rmonth
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rday
  write (*,*) rday
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rhour
  write (*,*) rhour
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rminute
  write (*,*) rminute
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) rsecond
  write (*,*) rsecond
  int_recno=int_recno+1

  conrad%cartesian%scan_end_epoch                =&
         &datetimeToEpochSecs(&
         & ryear,&
         & rmonth,&
         & rday,&
         & rhour,&
         & rminute,&
         &0)

   write (*,*) "conrad%cartesian%scan_end_epoch: ", conrad%cartesian%scan_end_epoch
      
  read(int_nunit,rec=int_recno)conrad%cartesian%n_of_slices
!  if (data_type == 2 ) &
!  & conrad%cartesian%n_of_slices=conrad%cartesian%n_of_slices/2
  write (*,*)"conrad%cartesian%n_of_slices: ", conrad%cartesian%n_of_slices
  int_recno=int_recno+1

      nrcslices=conrad%cartesian%n_of_slices
  
  write (*,*)"rel_recno=",rel_recno    
  read(rel_nunit,rec=rel_recno)conrad%radarinfo%base_alt
  write (*,*)conrad%radarinfo%base_alt
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno)conrad%radarinfo%antenna_height

! Slovenija!
!if (conrad%radarinfo%wmoid.eq.14024 ) then
!write(*,*) "Slovenija ",conrad%radarinfo%base_alt,"  ",conrad%radarinfo%antenna_height
!conrad%radarinfo%base_alt= conrad%radarinfo%antenna_height - 18
!conrad%radarinfo%antenna_height = 18
!endif


  write (*,*)conrad%radarinfo%antenna_height
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno)conrad%radarinfo%radar_lat_sphere
  write (*,*)conrad%radarinfo%radar_lat_sphere
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno)conrad%radarinfo%radar_lon_sphere
  write (*,*)conrad%radarinfo%radar_lon_sphere
  rel_recno=rel_recno+1

      conrad%radarinfo%radar_system     ="eec" 
      conrad%radarinfo%radar_software   ="RC" 

      !> rc_cartesian_st -> conrad_cartesian

      !> Allocate conrad slices array:
      if(.not.allocated(conrad%cartesian%slices)) then
         allocate(conrad%cartesian%slices(nrcslices),stat=iret)
         if(iret /= 0) then
            if(p2cverbosity>=CRITICAL)write(*,*) modname,subname,&
                 & "Allocation error (conrad%cartesian%slices): ",iret
            if(present(status)) then 
               status = ERRALLOCATIONERROR
               return
            else
               stop
            endif
         else
            if(p2cverbosity>=INFO2) write(*,*) modname,subname,&
                 &"Allocated slices array: ",&
                 & nrcslices
         endif
      endif

      !> rc_cartesian_st -> conrad_cartesianslice
      dopplermode=CTRUE         ! @warning
      if(p2cverbosity>=WARN) write(*,*) modname,subname,&
           &"Warning: Hardcoding doppler mode to ",dopplermode

      do islice=1,conrad%cartesian%n_of_slices
!         if(p2cverbosity>=LOOP1) 
write(*,*) modname,subname,&
              &"islice:",islice

  if (data_type == 1 ) then

         conrad%cartesian%slices(islice)%datatype     = CONRAD_DATATYPE_DBZ
  else if (data_type == 2 ) then
         conrad%cartesian%slices(islice)%datatype     = CONRAD_DATATYPE_VR
  endif
         
  read(rel_nunit,rec=rel_recno)conrad%cartesian%slices(islice)%elevation_angle
  write (*,*)conrad%cartesian%slices(islice)%elevation_angle
  rel_recno=rel_recno+1
 
  conrad%cartesian%slices(islice)%start_epoch= conrad%cartesian%scan_start_epoch
  conrad%cartesian%slices(islice)%end_epoch= conrad%cartesian%scan_end_epoch
         
  read(rel_nunit,rec=rel_recno) conrad%cartesian%slices(islice)%alpha
if (conrad%radarinfo%wmoid.eq.14024 )conrad%cartesian%slices(islice)%alpha = 0.5
  write (*,*) "alpha= ", conrad%cartesian%slices(islice)%alpha
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno) conrad%cartesian%slices(islice)%beta
if (conrad%radarinfo%wmoid.eq.14024 ) conrad%cartesian%slices(islice)%beta = 64
  write (*,*) "beta= ", conrad%cartesian%slices(islice)%beta
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno)conrad%cartesian%slices(islice)%radar_sensibility
  write (*,*)conrad%cartesian%slices(islice)%radar_sensibility
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno) conrad%cartesian%slices(islice)%radar_constant
  write (*,*) conrad%cartesian%slices(islice)%radar_constant
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno) conrad%cartesian%slices(islice)%azimuth_speed
  write (*,*) conrad%cartesian%slices(islice)%azimuth_speed
  rel_recno=rel_recno+1
         
  read(rel_nunit,rec=rel_recno) conrad%cartesian%slices(islice)%mean_freq
  write (*,*) conrad%cartesian%slices(islice)%mean_freq
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno) conrad%cartesian%slices(islice)%beamwidth
  write (*,*) conrad%cartesian%slices(islice)%beamwidth
  rel_recno=rel_recno+1

         conrad%cartesian%slices(islice)%radar_sensibility = -112
         conrad%cartesian%slices(islice)%radar_constant    = -112+30
!         conrad%cartesian%slices(islice)%azimuth_speed     = rmiss

         conrad%cartesian%slices(islice)%is_doppler_mode   = dopplermode ! @warning
!         conrad%cartesian%slices(islice)%mean_freq  = rmiss
!         conrad%cartesian%slices(islice)%beamwidth  = rmiss


  read(rel_nunit,rec=rel_recno)conrad%cartesian%slices(islice)%zr_a
  write (*,*)conrad%cartesian%slices(islice)%zr_a
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno)conrad%cartesian%slices(islice)%zr_b
  write (*,*)conrad%cartesian%slices(islice)%zr_b
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno)conrad%cartesian%slices(islice)%x_pix_size
  write (*,*)conrad%cartesian%slices(islice)%x_pix_size
  rel_recno=rel_recno+1

  read(rel_nunit,rec=rel_recno)conrad%cartesian%slices(islice)%y_pix_size
  write (*,*)conrad%cartesian%slices(islice)%y_pix_size
  rel_recno=rel_recno+1

  read(int_nunit,rec=int_recno)conrad%cartesian%slices(islice)%x_size
  write (*,*)conrad%cartesian%slices(islice)%x_size
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno)conrad%cartesian%slices(islice)%y_size
  write (*,*)conrad%cartesian%slices(islice)%y_size
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno)conrad%cartesian%slices(islice)%buffer_size
  write (*,*)conrad%cartesian%slices(islice)%buffer_size
  int_recno=int_recno+1

  read(int_nunit,rec=int_recno) conrad%cartesian%slices(islice)%flags_size
  write (*,*) conrad%cartesian%slices(islice)%flags_size
  int_recno=int_recno+1

  if (data_type == 1 ) then
  conrad%cartesian%slices(islice)%pix_obs_min=1
  conrad%cartesian%slices(islice)%pix_obs_max=254
  else if (data_type == 2 ) then
  conrad%cartesian%slices(islice)%pix_obs_min=1
  conrad%cartesian%slices(islice)%pix_obs_max=240
  endif

write(*,*) "Allocate conrad buffer array: "
write(*,*) "slice= ", islice
write(*,*) ""
write(*,*) ""
write(*,*) ""

         !> Allocate conrad buffer array:
         conrad%cartesian%slices(islice)%buffer_size=&
              &conrad%cartesian%slices(islice)%x_size&
              &*conrad%cartesian%slices(islice)%y_size
         if(.not.&
              &allocated(conrad%cartesian%slices(islice)%buffer))then
            allocate(conrad%cartesian%slices(islice)%buffer(&
                 &conrad%cartesian%slices(islice)%buffer_size),stat=iret)
            if(iret /= 0) then
!               if(p2cverbosity>=WARN)
write(*,*) modname,subname,&
                    & "Allocation error (conrad%cartesian%slices(islice)%buffer): ",iret
               if(present(status)) then 
                  status = ERRALLOCATIONERROR
                  return
               else
                  stop
               endif
            else
!               if(p2cverbosity>=INFO2) 
write(*,*) modname,subname,&
                 &"Allocated buffer array: ",&
                 &conrad%cartesian%slices(islice)%buffer_size
            endif
         else
!            if(p2cverbosity>=CRITICAL) i
write(*,*) modname,subname,&
                 &"Array already allocated. Unexpected. @TODO Check su&
                 &itability"
            stop
         endif

  read(data_unit, rec=data_recno ) conrad%cartesian%slices(islice)%buffer
  data_recno= data_recno + 1

         !> Allocate conrad flags array:
         conrad%cartesian%slices(islice)%flags_size=&
              &conrad%cartesian%slices(islice)%x_size&
              &*conrad%cartesian%slices(islice)%y_size
         if(.not.&
              &allocated(conrad%cartesian%slices(islice)%flags))then
            allocate(conrad%cartesian%slices(islice)%flags(&
                 &conrad%cartesian%slices(islice)%flags_size),stat=iret)
            if(iret /= 0) then
!               if(p2cverbosity>=CRITICAL)
write(*,*) modname,subname,&
                    & "Allocation error (conrad%cartesian%slices(islice)%flags): ",iret
               if(present(status)) then 
                  status = ERRALLOCATIONERROR
                  return
               else
                  stop
               endif
            else
!               if(p2cverbosity>=INFO2) i
write(*,*) modname,subname,&
                 &"Allocated flags array: ",&
                 &conrad%cartesian%slices(islice)%flags_size
            endif
         else
!            if(p2cverbosity>=CRITICAL) i
write(*,*) modname,subname,&
                 &"Array already allocated. Unexpected. @TODO Check su&
                 &itability"
            stop
         endif

         !> Transfer
  if (data_type == 1 ) then  ! "DBZ"
  
n_is_data = 0

  do flags_i=1, 512*512

      if (conrad%cartesian%slices(islice)%buffer(flags_i) .eq. 255 ) then

        conrad%cartesian%slices(islice)%flags(flags_i)%is_nodata = CTRUE
        conrad%cartesian%slices(islice)%flags(flags_i)%is_rain   = CFALSE

      else

        conrad%cartesian%slices(islice)%flags(flags_i)%is_nodata = CFALSE

        if (conrad%cartesian%slices(islice)%buffer(flags_i) .gt.  &
     &      conrad%cartesian%slices(islice)%beta )                &
     &  then
        conrad%cartesian%slices(islice)%flags(flags_i)%is_rain   = CTRUE
n_is_data = n_is_data + 1

        else
        conrad%cartesian%slices(islice)%flags(flags_i)%is_rain   = CFALSE
        conrad%cartesian%slices(islice)%buffer(flags_i) = 0 
        endif

      endif

      conrad%cartesian%slices(islice)%flags(flags_i)%is_blocked = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%block_percent = IMISS
      conrad%cartesian%slices(islice)%flags(flags_i)%is_seaclutter = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%is_groundclutter = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%is_otherclutter = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%clutter_probability= CUNSET

     conrad%cartesian%slices(islice)%flags(flags_i)%is_drizzle          = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_largedrops       = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_rainhail         = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_sleet            = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_hail             = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_drysnow          = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_slush            = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_crystals         = CUNSET


  enddo

write(*,*)"slice= ",islice," n_is_data = ",n_is_data 
write(*,*) "alpha= ",conrad%cartesian%slices(islice)%alpha, " aeta= ",conrad%cartesian%slices(islice)%beta

  conrad%cartesian%slices(islice)%beta = &
  &-conrad%cartesian%slices(islice)%alpha * conrad%cartesian%slices(islice)%beta
write(*,*) "alpha= ",conrad%cartesian%slices(islice)%alpha, " aeta= ",conrad%cartesian%slices(islice)%beta

  else if (data_type == 2 ) then  !  "VEL"
  
  do flags_i=1, 512*512

      if (conrad%cartesian%slices(islice)%buffer(flags_i) .eq. 0 ) then
        conrad%cartesian%slices(islice)%flags(flags_i)%is_nodata = CTRUE
        conrad%cartesian%slices(islice)%flags(flags_i)%is_rain   = CFALSE
      else
        conrad%cartesian%slices(islice)%flags(flags_i)%is_nodata = CFALSE
        conrad%cartesian%slices(islice)%flags(flags_i)%is_rain   = CTRUE
      endif

      conrad%cartesian%slices(islice)%flags(flags_i)%is_blocked = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%block_percent = IMISS
      conrad%cartesian%slices(islice)%flags(flags_i)%is_seaclutter = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%is_groundclutter = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%is_otherclutter = CUNSET
      conrad%cartesian%slices(islice)%flags(flags_i)%clutter_probability= CUNSET

     conrad%cartesian%slices(islice)%flags(flags_i)%is_drizzle          = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_largedrops       = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_rainhail         = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_sleet            = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_hail             = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_drysnow          = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_slush            = CUNSET
     conrad%cartesian%slices(islice)%flags(flags_i)%is_crystals         = CUNSET


  enddo
  endif

write(*,*) "End of flags"
      enddo

    status=0
    goto 101
100 status=1
     write(*,*) "Missing file ",filename,"."
101 continue

write(*,*) "CLOSING FILES!!!"

  close (unit=char_unit)
  close (unit=int_nunit)
  close (unit=rel_nunit)
  close (unit=data_unit)
      return
    end subroutine rcCartZ2conradCartZ

    subroutine read_rc(status)
        integer,optional,intent(out)::status    !< return value
        INTEGER :: i, na
        CHARACTER(len=255) :: arg

write(*,*) " **** read_rc ****"
        na= iargc();
        call getargs_no(na);

write(*,*) "--- Arguments:"
        DO i = 0, na
          CALL getarg(i, arg)
write(*,*) i," ", arg
          call Get_F_Arg( arg//char(0) )
        END DO

      call print_args()
write(*,*) "ˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇ"
      call read_radar_data(i)
      status = i

write(*,*) "read_radar_data()"
write(*,*) "ˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇˇ"
      return
    end subroutine read_rc

end module RC_2conrad