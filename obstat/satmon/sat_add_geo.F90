!+ Module for adding fields from several netCDF files, output to first netCDF 
!-------------------------------------------------------------------------------

PROGRAM sat_add_geo

!-------------------------------------------------------------------------------
!
! Description:
!    The program reads netCDF files containing accumulated but not yet
!    normalized fields on a geographical grid. The fields are
!    added and then written back to the first specified netCDF file
!    (its original contents is thus overwritten !!),
!    headers of date and times contained are updated.
!
!    WARNING: NO check for exp-id is done when adding different files !!
!             (this enables e.g. to combine results of e-suite and following ops)
!             NO check of satellite and sensor is done !!
!             (this enables to combine e.g. two MET of two NOAA satellite files)
!             => header information of the first file is kept
!
! Warning : Assumption about netCDF file : missing data value stored as
!            attribute 'missing_value' with variable 'number'
!
! ToDo : No header updates yet
!         - num_tot : numbers of files for different hours but same dates
!                     need to be added, (check on dates necessary)
!         - num_tot and dates : joined in case of files that cover different periods
!         - hours information in header : change to string which has room for
!                     00,...24 (in creation of files), so that all hours added
!                     here can be correctly added to global_attr line
!         - introduce additional global title where all satellite names are
!           given in case of files for different satellites being added
!         
!
! Author : Christina K"opken, stc@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010705   Christina K"opken
!            20030227	Lueder v. Bremen: cname_sat, cname_instr LEN=8 --> LEN=16
!            20030508	Jonathan Smith: declaration of maxchan moved to mod_sat_common
!            20040722	Gerald van der Grijn: file_in, cfieldname, cfieldtitle LEN=80 --> LEN=120
!            20040728	Gerald van der Grijn: added mode EARS
!            20050327   Matt Szyndel: added MTSAT
!==================================================================================================

! Modules used:    
!-------------------------------------------------------------------------------

USE  mod_sat_common, ONLY : maxchan     ! maximal number of channels/levels for one single measurement

! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  IMPLICIT NONE

! some size parameters are hardcoded since probably fixed - if needed to be
! variable, use input of them 
  INTEGER, PARAMETER  :: &
    n_newcomment=2 ,&! number of new comments to netCDF file
    maxfile=24  ,&! maximal number of input files
    maxfields=10,&! max number of 3D geo-fields in netCDF files
    maxdates=366*24  ! maximal number of data entries in dates array in both
                     ! each input file and all of them combined

! 1. Variables for info on the netCDF file content
!-----------------------------------------------
  TYPE header_info
    CHARACTER(LEN=80) :: expver      ,& ! experiment id
                         ctitle      ,& ! file title
                         chour          ! hour in file
    INTEGER           :: satellite   ,& ! satellite number
                         sensor      ,& ! instrument to treat
                         date_start  ,& ! first date in average 
                         date_end       ! last date in average
    LOGICAL           :: l_normalized   ! indicator for normalized fields
  END TYPE
  TYPE(header_info)   :: header         

  TYPE grid
    REAL       :: rwest   ,&
                  rnorth  ,&
                  dlon    ,&
                  dlat
    INTEGER    :: nlon    ,&
                  nlat
  END TYPE
  TYPE(grid)   :: grid_def

! 2. Variables to select channels and fields
!--------------------------------------------
  INTEGER :: &
    nfields      ,&! number of fields to plot
    nselect      ,&! number of channels/levels to treat
    isel_chan(maxchan)=0   ! list of channels/levels to treat

  CHARACTER (LEN=120):: &
    file_in(maxfile)=" "       ,& ! names of input files
    cfieldname(maxfields)=" "  ,& ! selected fields
    cfieldtitle(maxfields)=" "    ! selected fields

! 3. Variables and arrays for (added) data, (updated) header info
!----------------------------------------------------------------

  CHARACTER(LEN=80)     :: &
    chour_1                ,&! hour info from first file
    chour_new              ,&! updated hour info for output
    add_hour_comment       ,&! new comment in file in case of added hours
    add_sat_comment        ,&! new comment in file in case of added satellites
    comment(n_newcomment)    !

  INTEGER      ::   &
    ndates                 ,&! number of dates in input
    add_ndates=0           ,&! number of dates in added fields for output
    add_hour(0:23)=-1,i      ! indicators for hours present in added fields

  INTEGER, ALLOCATABLE   :: &
    dates(:)        ,&! number of dtaes in input
    add_dates(:)    ,&! number of dtaes in input
    num_tot(:,:)    ,&! number of dtaes in input
    add_num_tot(:,:)  ! number of dtaes in input

  REAL, ALLOCATABLE ::  &
    array(:,:,:,:)     ,&! all data fields as (lat,lon,channels,field)
    add_array(:,:,:,:)   ! all data fields as (lat,lon,channels,field)
  REAL              :: miss_nc    ! default value used in netCDF

! 4. Other
!-----------------------
  LOGICAL           :: &
    l_info        ,& !
    l_check

  INTEGER           :: &
    nfiles       ,&! number of input files to add
    ifile,jf     ,&! loop index
    ind_number   ,&! position of field 'number of data' (within array)
    maxlat       ,&! max number of lat lines
    maxlon       ,&! max number of lon lines
    nchan        ,&! number of channels for a satellite/sensor
    satellite_1  ,&!
    sensor_1

  CHARACTER (LEN=8)   :: &
    mode           ,&! mode of program run
    class_sat        ! class_sat of data treated (different satellite numbering !)
  CHARACTER (LEN=16)   :: &
    cname_sat      ,&! name of satellite
    cname_instr      ! name of satellite instrument

! 4. input namelist
!------------------
  NAMELIST /input/mode,class_sat,maxlat,maxlon,nfiles,file_in

!-------------------------------------------------------------------------------
! Begin of program sat_add_geo
!-------------------------------------------------------------------------------
  PRINT *,'Begin of program sat_add_geo'
!-------------------------------------------------------------------------------
! Section 1. read namelist
!-------------------------------------------------------------------------------
  READ(*,input,END=10)
10 CONTINUE
  WRITE(*,input)

  PRINT *,'Running mode :',mode,class_sat
  PRINT *,'Number of files to add (output to FILE 1 !!)  :',nfiles

  grid_def%nlat=maxlat
  grid_def%nlon=maxlon

  add_sat_comment=' '
  add_hour_comment=' '

!-------------------------------------------------------------------------------
! Section 1b. Allocate fields
!-------------------------------------------------------------------------------

  ALLOCATE(  dates(maxdates) )
  ALLOCATE(  add_dates(maxdates) )
  ALLOCATE(  num_tot(maxchan,maxdates) )
  ALLOCATE(  add_num_tot(maxchan,maxdates))
  dates = 0 ; add_dates = 0 ; num_tot = 0 ; add_num_tot = 0 

  ALLOCATE( array(maxlon,maxlat,maxchan,maxfields) )
  array=0.

!-------------------------------------------------------------------------------
! Section 2. Loop over files
!-------------------------------------------------------------------------------

loop_over_files :  DO ifile=1,nfiles
!-------------------------------------------------------------------------------
! Section 2a. Open file and read fields
!-------------------------------------------------------------------------------
!    1st file : get info on grid, file header, contained fields and channels
! >= 2nd file : channels and fields as found in the first file are selected
!               in_select_geo_nc is called with l_check=.true. to check consistency
!                         of the grids and fields/channels contained
!-------------------------------------------------------------------------------

  PRINT *,' '
  PRINT *,'Reading data from file ',ifile,' :',file_in(ifile)
  IF (ifile == 1) THEN
     l_info=.true.
     l_check=.false.
     nselect=maxchan
     nfields=maxfields
  ELSE
     l_info=.false.
     l_check=.true.
  ENDIF
  CALL in_select_geo_nc(file_in(ifile),l_info,l_check                  ,&
                 maxchan,maxfields,nselect,isel_chan            ,&
                 nfields,cfieldname,cfieldtitle                 ,&
                 grid_def,header                                ,&
                 ndates,dates,num_tot                           ,&
                 array,ind_number,miss_nc)

! PRINT *,'header   ',header
! PRINT *,'grid_def ',grid_def
  PRINT *,'Number of fields found :',nfields
  PRINT *,'Number of channels/ids :',nselect,isel_chan(1:nselect)
  PRINT *,'Position of number     :',ind_number
  PRINT *,'Number of dates entries:',ndates
  PRINT *,'First and last date    :',dates(1),dates(ndates)
  PRINT *,'Number of data 1st/last:',num_tot(1,1),num_tot(1,ndates)

  IF (header%l_normalized) THEN
     PRINT *,'Fields in input file are already normalized'
     PRINT *,'Option to start from normalized fields not implememnted'
     STOP
  ENDIF

!-------------------------------------------------------------------------------
! Section 2b. Add fields to added array (in_select_geo_nc ensures that the same 
!             fields have corresposnding positions)
!-------------------------------------------------------------------------------

  IF (ifile == 1) THEN
     PRINT *,'Allocate array for added fields'
     ALLOCATE( add_array(grid_def%nlon,grid_def%nlat,nselect,nfields) )
     add_array=0.

     satellite_1=header%satellite
     sensor_1   =header%sensor
     chour_1    =header%chour
  ELSE
!    check for the same sensors
!    IF (satellite_1 /= header%satellite .or. sensor_1 /= header%sensor) &
     IF (sensor_1 /= header%sensor) &
        STOP 'I don''t like to add data of different sensors ... '
  ENDIF

  DO jf=1,nfields
     IF (jf == ind_number) CYCLE
     WHERE ( array(:,:,:,ind_number) == miss_nc ) 
       array(:,:,:,jf) = 0.
     END WHERE
  ENDDO
  WHERE ( array(:,:,:,ind_number) == miss_nc ) array(:,:,:,ind_number) = 0.
    
  add_array = add_array +          &
              array(1:grid_def%nlon,1:grid_def%nlat,1:nselect,1:nfields)

  PRINT *,' '
  PRINT *,'Updated field, number min/max :',MINVAL(add_array(:,:,:,ind_number)) ,&
                                            MAXVAL(add_array(:,:,:,ind_number))
! PRINT *,'Updated field,  :',MINVAL(add_array(:,:,:,3)) ,&
!                             MAXVAL(add_array(:,:,:,3))
! PRINT *,'(1,90,1,2),(20,110,1,3)',add_array(1,90,1,2),add_array(20,110,3,1)
! PRINT *,'(345,70,1,9),(180,20,2,4)',add_array(345,70,1,9),add_array(180,20,2,4)

!-------------------------------------------------------------------------------
! Section 2c. Update header information
!             (Date and num_tot fields are just joined, not sorted)
!-------------------------------------------------------------------------------

    IF (add_ndates+ndates > maxdates) THEN
        PRINT *,'Too many dates in added file, increase maxdates'
        STOP
    ENDIF
    add_dates(add_ndates+1:add_ndates+ndates)=dates(1:ndates)
    add_num_tot(1:nselect,add_ndates+1:add_ndates+ndates)=num_tot(1:nselect,1:ndates)
    add_ndates=add_ndates+ndates

    READ(header%chour,'(i2.2)') i
    add_hour(i)=i
    IF (ifile == 1 .or. header%chour /= chour_1) THEN
       IF (ifile > 1) &
       add_hour_comment=add_hour_comment(1:LEN_TRIM(add_hour_comment))//','
       add_hour_comment=add_hour_comment(1:LEN_TRIM(add_hour_comment))//&
                        header%chour(1:LEN_TRIM(header%chour)-3)
    ENDIF

    IF (ifile == 1 .or. header%satellite /= satellite_1) THEN
       CALL init_sat_info(mode,class_sat,header%satellite,header%sensor,&
                          nchan,cname_sat,cname_instr)
       IF (ifile > 1) &
       add_sat_comment=add_sat_comment(1:LEN_TRIM(add_sat_comment))//','
       add_sat_comment=add_sat_comment(1:LEN_TRIM(add_sat_comment))//&
                       cname_sat(1:LEN_TRIM(cname_sat))
    ENDIF

  ENDDO loop_over_files

  comment(1)=add_hour_comment(1:LEN_TRIM(add_hour_comment))//' UTC'
  comment(2)=add_sat_comment
  IF (.not.ANY(add_hour == -1)) THEN
     chour_new='all'
  ELSE
!    chour_new=chour_1
     chour_new='added'
  ENDIF

!-------------------------------------------------------------------------------
! Section 3. Write added data and updated header back to first file
!-------------------------------------------------------------------------------
  PRINT *,' '
  PRINT *,'Accumulation of fields finished'
  PRINT *,'Output of accumulated fields for #dates/date range :',&
           add_ndates,add_dates(1),add_dates(add_ndates)
  PRINT *,'Number of accumulated data :',&
           add_num_tot(1,1),add_num_tot(1,add_ndates)
  PRINT *,'Added comment 1 ',TRIM(comment(1))
  PRINT *,'Added comment 2 ',TRIM(comment(2))
  PRINT *,'Updated hour_of_day string :',chour_new

! PRINT *,'Updated field, number min/max :',MINVAL(add_array(:,:,:,ind_number)) ,&
!                                           MAXVAL(add_array(:,:,:,ind_number))

! Set undefined value where no data in added field
!------------------------------------------------
  DO jf=1,nfields
     IF (jf == ind_number) CYCLE
     WHERE ( add_array(:,:,:,ind_number) < 1. )       
       add_array(:,:,:,jf) = miss_nc
     END WHERE
  ENDDO
  WHERE ( add_array(:,:,:,ind_number) < 1. ) add_array(:,:,:,ind_number) = miss_nc

  CALL out_update_geo_nc(file_in(1),l_check                            ,&
                 maxchan,maxfields,nselect,isel_chan            ,&
                 nfields,cfieldname,cfieldtitle                 ,&
                 grid_def,header                                ,&
                 add_ndates,add_dates(1:add_ndates)             ,&
                            add_num_tot(1:nselect,1:add_ndates) ,&
                 add_array,n_newcomment,comment(1:n_newcomment),chour_new)

!-------------------------------------------------------------------------------
! END PROGRAM sat_add_geo

CONTAINS


! Subroutine to read info/fields from geo netCDF file
!-------------------------------------------------------------------------------
SUBROUTINE in_select_geo_nc(file_nc,l_info,l_check                         ,&
                     maxchan,maxfields,nselect,isel                 ,&
                     nfields,cfieldname,cfieldtitle                 ,&
                     grid_def,header                                ,&
                     ndates,dates,num_tot                           ,&
                     array,ind_number,miss_nc)
!-------------------------------------------------------------------------------
!
!  Purpose: Reads netCDF file and hands back requested field arrays
!     l_info=.true.  : read and only give info about dimensions and fields
!                      contained in file, info handed back in cfieldname(:),
!                      cfieldtitle(:) and isel(1:nselect)
!     l_check=.true. : do check on dimensions and select fields and channels
!                      specified in cfieldname(:) and isel(1:nselect)
!
!  Usage : if l_info=.true. and l_check=.false. specify on call
!             nselect=maxchan and nfields=maxfields
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INCLUDE  'netcdf.inc'

! 1. input/output variables
!-------------------------------------------------------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
    file_nc       ! file_name

  LOGICAL, INTENT(IN)   :: l_info  ,& ! =.true. read and only give info about
                                      ! dimensions and fields contained in file
                           l_check    ! =.true. do check on dimensions and fields


  INTEGER, INTENT(IN)   ::  &
    maxchan,maxfields                 ! max number of channels, fields

  CHARACTER (LEN=*), INTENT(INOUT) :: &
    cfieldname(:)  ,&! variable name of fields to select / fields found
    cfieldtitle(:)   ! long_name of fields to select / fields found

  INTEGER, INTENT(INOUT)   ::  &
    nselect,isel(:)           ,&! channels found/o select and their numbers
    nfields                     ! number of fields found

  INTEGER, INTENT(OUT)    :: &
    ind_number                        ! index of the field 'number' (in 1,..nfield)

! TYPE header_info
!   CHARACTER(LEN=80) :: expver      ,& ! experiment id
!                        ctitle      ,& ! file title
!                        chour          ! hour in file
!   INTEGER           :: satellite   ,& ! satellite number
!                        sensor      ,& ! instrument to treat
!                        date_start  ,& ! first date in average 
!                        date_end       ! last date in average
!   LOGICAL           :: l_normalized   ! indicator for normalized fields
! END TYPE
  TYPE(header_info), INTENT(OUT)   ::  &
    header         

! TYPE grid
!   REAL       :: rwest   ,&
!                 rnorth  ,&
!                 dlon    ,&
!                 dlat
!   INTEGER    :: nlon    ,&
!                 nlat
! END TYPE
  TYPE(grid), INTENT(INOUT)        ::   &
    grid_def

  INTEGER, INTENT(OUT)  ::  &
    ndates                 ,&! number of dtaes in input
    dates(:)               ,&! number of dtaes in input
    num_tot(:,:)             ! number of dtaes in input

  REAL, INTENT(OUT)     ::  &
!    array(grid_def%nlon,grid_def%nlat,maxchan,maxfields)     ,&!
     array(:,:,:,:)     ,&!
     miss_nc

! 2. Local variables
!-------------------------------------------------------------------------------
  CHARACTER(LEN=80)   ::       &
    cfield_in(maxfields)      ,&!
    cfieldt_in(maxfields)
  INTEGER       :: &
    ind_chan(maxchan)         ,&!
    varid_field(maxfields)    ,&!
    varid_fin(maxfields)      ,&!
    nfield_in                 ,&!
    i,j,jf,k,ichan            ,&!
    ierr

! 3. Variables for netCDF
!-----------------------
  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.

  INTEGER       :: &
    ncid        ,&! current file unit
    iret        ,&! return code
    ndims       ,&! # of global dimensions in netCDF file
    nvars       ,&! # of ariables in netCDF file
    natts       ,&! # of global attributes
    recdim      ,&! record dimension
    start_time  ,&!
    count_time  ,&!

    nvatts      ,&! # of attributes assoc to given var
    nvdims      ,&! # of variable dimensions
    dimsiz      ,&! array holding dimension sizes

    attype      ,&! netCDF attribute type
    attlen      ,&! attribute length
    varid       ,&! variable handle
    vartyp      ,&! netCDF variable type
    varid_chan=-1      ,&! pointer to stored channel array
    varid_t=-1         ,&! pointer to times array
    varid_ntot=-1      ,&! pointer to total number of data array
    varid_num=-1       ,&! pointer to obs
    varid_obs=-1       ,&! pointer to obs
    varid_fg_dep=-1    ,&! pointer to FG departures
    varid_an_dep=-1    ,&! pointer to analysis departures
    varid_bcor=-1      ,&! pointer to  bias cirrections
    varid_obs_rms=-1   ,&! pointer to obs
    varid_fg_rms=-1    ,&! pointer to FG departures
    varid_an_rms=-1    ,&! pointer to analysis departures
    varid_bcor_rms=-1  ,&! pointer to  bias cirrections

    varsize_t          ,&!
    varsize_lon       ,&!
    varsize_lat       ,&!
    varsize_nchan      ,&!
    ival1(maxchan)       !

  INTEGER, ALLOCATABLE    :: &
    num_tot_in(:,:)  ,&!
    start(:)    ,&! indices for start of each dimension of the 3D field arrays
    count(:)      ! size of each of the dimensionss of the 3D field arrays

  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions

  REAL   :: &
    rval1       !
  CHARACTER (LEN=31) :: &
    attnam    ,&! attribute name
    varnam    ,&! variable names
    dimnam      ! dimension names

  CHARACTER (LEN=250) :: &
    text1

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text      ! text data area

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval      ! numerical data area

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival        ! numerical data area

  REAL, ALLOCATABLE   ::  data(:,:,:)


!-------------------------------------------------------------------------------
! Begin Subroutine in_select_geo_nc
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read averages on geographical grid'

  varid_field(nfields)=-1
  ind_chan(nselect)=-1

  ierr = 0
!-------------------------------------------------------------------------------
! Section 1:  Open netCDF file and read global info
!             Get number of dimensions, variables, and read global attributes.
!             Check grid and selected channels of the field
!-------------------------------------------------------------------------------

  PRINT *,'Read global attributes of netCDF file :',file_nc

  iret = nf_open(file_nc,nf_nowrite,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)

  header%l_normalized=.true.
  DO j=1,natts
    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths

! read a global attribute
    ival1 = iundef
    rval1 = rundef
    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
      PRINT *,attnam,(text(k),k=1,attlen)
      DO k=1,attlen
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
      PRINT *,attnam,(ival(k),k=1,attlen)
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
      PRINT *,attnam,(rval(k),k=1,attlen)
      rval1=rval(1)
      deallocate(rval)
    ENDIF

! get information from header and grid definitions, check if requested
    IF (attnam == 'satellite') THEN
       header%satellite=ival1(1)
    ELSEIF (attnam == 'sensor') THEN
       header%sensor=ival1(1)
!   ELSEIF (attnam == 'codetype' .and. codetype /= ival1(1)) THEN
!      STOP 'Wrong codetype in netCDF file'
    ELSEIF (attnam == 'expver') THEN
      WRITE(header%expver,'(a)') text1(1:attlen) 
    ELSEIF (attnam == 'title') THEN
      WRITE(header%ctitle,'(a)') text1(1:attlen) 
    ELSEIF (attnam == 'date_start') THEN
      header%date_start=ival1(1)
    ELSEIF (attnam == 'hour_of_day') THEN
      WRITE(header%chour,'(a)') text1(1:attlen)
    ELSEIF (attnam == 'comment1') THEN
      IF (text1(1:30) == TRIM('Mean fields not normalized yet')) header%l_normalized=.false.
!   ELSEIF (attnam == 'date_end') THEN
!     WRITE(cdate_end,'(i10)') ival1(1)
    ELSEIF (attnam == 'lon_west') THEN
       IF(l_info) grid_def%rwest=rval1
       IF(l_check .and. grid_def%rwest /= rval1) &
          STOP 'Wrong western longitude in netCDF file grid'
    ELSEIF (attnam == 'lat_north' ) THEN
       IF(l_info) grid_def%rnorth=rval1
       IF(l_check .and. grid_def%rnorth /= rval1 ) &
          STOP 'Wrong northern latitude in netCDF file grid'
    ELSEIF (attnam == 'del_lon') THEN
       IF(l_info) grid_def%dlon=rval1
       IF(l_check .and. grid_def%dlon /= rval1) &
          STOP 'Wrong longitude resolution in netCDF file grid'
    ELSEIF (attnam == 'del_lat') THEN
       IF(l_info) grid_def%dlat=rval1
       IF(l_check .and. grid_def%dlat /= rval1) &
          STOP 'Wrong latitude resolution in netCDF file grid'
    ELSEIF (attnam == 'nlon') THEN
       IF(grid_def%nlon < ival1(1)) STOP 'Too many lon-lines in netCDF file grid'
       IF(l_info) grid_def%nlon=ival1(1)
       IF(l_check .and. grid_def%nlon /= ival1(1)) &
          STOP 'Wrong number of longitude lines in netCDF file grid'
    ELSEIF (attnam == 'nlat') THEN
       IF(grid_def%nlat < ival1(1)) STOP 'Too many lat-lines in netCDF file grid'
       IF(l_info) grid_def%nlat=ival1(1)
       IF(l_check .and. grid_def%nlat /= ival1(1)) &
          STOP 'Wrong number of latitude lines in netCDF file grid'
    ELSEIF (attnam == 'channels') THEN
      IF(l_info) THEN
         isel(:)=ival1(:)
         ind_chan(:)=ival1(:)
         nselect=attlen
      ENDIF
      IF (l_check) THEN
         DO i=1,nselect
           DO k=1,attlen
              IF (isel(i) == ival1(k)) ind_chan(i) = k
           ENDDO
         ENDDO
         IF (MINVAL(ind_chan(1:nselect)) < 0) THEN
            PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
            PRINT *, 'Channels required  : ',isel(1:nselect)
            STOP 'I stop'
         ENDIF
      ENDIF
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: Get variable names, set pointers to the fields
!            Check variable types and dimensions
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read variables names, check and select the fields'

! set dimension sizes, used then for cheking that all fields have the
! same dimensions
  varsize_lon=-1
  varsize_lat=-1
  varsize_nchan=-1
  nfield_in=0

  jf=0
  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

! get pointers and dimensions of the date and geo-field arrays
    IF(varnam == 'date') THEN
       iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
       varid_t=varid  
       varsize_t=dimsiz
    ELSEIF(varnam == 'num_tot') THEN
       iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
       varid_ntot=varid
    ELSEIF(varnam /= 'lon' .and. varnam /= 'lat' .and. varnam /= 'nchan' ) THEN
      IF (nvdims /= 3 ) STOP 'Wrong number of dimension of geo arrays (1)'
      DO j=1,nvdims
         iret=nf_inq_dim(ncid,vdims(j),dimnam,dimsiz)
         IF (dimnam == 'lon' .and. j== 3) varsize_lon=dimsiz
         IF (dimnam == 'lat' .and. j== 2) varsize_lat=dimsiz
         IF (dimnam == 'nchan' .and. j== 1) varsize_nchan=dimsiz
      ENDDO
! get missing data value
      jf=jf+1
      IF(varnam == 'number' ) THEN
         iret=nf_get_att_real(ncid,varid,'missing_value',miss_nc)
         PRINT *,'Missing data value from field : ',varnam,miss_nc
         ind_number=jf
      ENDIF

! store info on which fields are in file and where to find them
      cfield_in(jf)=varnam
      varid_fin(jf)=varid
      iret=nf_get_att_text(ncid,varid,'long_name',cfieldt_in(jf))
      nfield_in=nfield_in+1

    ENDIF

  ENDDO varid_loop

! check if needed fields are in file
  IF (.not.l_check) THEN           ! all fields are taken
     cfieldname(:)=cfield_in(:)
     varid_field(:)=varid_fin(:)
     cfieldtitle(:)=cfieldt_in(:)
     nfields=nfield_in
     ind_number=ind_number
  ELSE                             ! just select the requested fields
     DO jf=1,nfields
        DO i=1,nfield_in
           IF (cfieldname(jf) == cfield_in(i)) THEN
               varid_field(jf)=varid_fin(i)
               cfieldtitle(jf)=cfieldt_in(i)
           ENDIF
           IF (cfieldname(jf) == 'number') ind_number=jf
        ENDDO
     ENDDO
     IF (ANY(varid_field < 0)) THEN   ! any field not found in file ?
        PRINT *, 'Not all fields found in netCDF file, please check !'
        PRINT *, 'fields required  : ',isel(1:nselect),cfieldname(1:nfields)
        STOP 'I stop'
     ENDIF
  ENDIF

!-------------------------------------------------------------------------------
! Section 3: Read fields
!-------------------------------------------------------------------------------
! Section 3a: Read fields of dates and total number of data per date
!-------------------------------------------------------------------------------
  PRINT *,'Read fields of dates and total number of data per date'
  ALLOCATE (start(1))
  ALLOCATE (count(1))
  start(1)=1
  count(1)=varsize_t
  IF (varsize_t > SIZE(dates)) STOP 'Array for dates,num_tot too small in in_geo_in'

  iret=nf_get_var_int(ncid, varid_t, dates)
  call check_err(iret)

  ndates=varsize_t

  DEALLOCATE (start)
  DEALLOCATE (count)

! read total number of data per channel and date (fill with default in case
! data are not present in file)
  IF (varid_ntot == -1) THEN
     num_tot=-1
  ELSE
     ALLOCATE (start(2))
     ALLOCATE (count(2))
     start(1)=1
     count(1)=varsize_nchan
     start(2)=1
     count(2)=varsize_t

     ALLOCATE (num_tot_in(varsize_nchan,varsize_t))
   
     iret=nf_get_var_int(ncid, varid_ntot, num_tot_in)
     call check_err(iret)

     num_tot(1:varsize_nchan,1:varsize_t) = num_tot_in

     DEALLOCATE (num_tot_in)
     DEALLOCATE (start)
     DEALLOCATE (count)
  ENDIF

!-------------------------------------------------------------------------------
! Section 3b: Read geo-fields (3 dimensions, fixed, can be flexible if needed)
!-------------------------------------------------------------------------------
  ALLOCATE (start(3))
  ALLOCATE (count(3))
  start(1)=1
  start(2)=1
  start(3)=1
  count(1)=varsize_nchan
  count(2)=grid_def%nlat
  count(3)=grid_def%nlon

  ALLOCATE ( data(varsize_nchan,grid_def%nlat,grid_def%nlon) )

! read all chennels of requested field and select then channels required
  DO jf=1,nfields

     PRINT *,'Read field: ',TRIM(cfieldname(jf)),varid_field(jf)
     iret=nf_get_var_real(ncid, varid_field(jf), data)
     call check_err(iret)

     DO ichan=1,nselect
!     PRINT *,'   selected channel indices:',ichan,isel(ichan),ind_chan(ichan)
      DO i=1,grid_def%nlat
        array(1:grid_def%nlon,i,ichan,jf) = data(ind_chan(ichan),i,1:grid_def%nlon)
      ENDDO
     ENDDO

  ENDDO

  iret = nf_close(ncid)

!-------------------------------------------------------------------------------
END SUBROUTINE in_select_geo_nc

! Subroutine to write into existing geo netCDF file
!-------------------------------------------------------------------------------
SUBROUTINE out_update_geo_nc(file_nc,l_check                         ,&
                     maxchan,maxfields,nselect,isel                 ,&
                     nfields,cfieldname,cfieldtitle                 ,&
                     grid_def,header                                ,&
                     ndates,dates,num_tot                           ,&
                     array,n_newcomment,comment,chour_new)
!-------------------------------------------------------------------------------
!
!  Purpose: Reads netCDF file, checks contents compared to grid_def, header
!           and overwrites fields with date,num_tot,array
!           Adds new comments if n_newcomment > 0, updates hour_of_day attribute
!           if necessary
!     l_check=.true. : do check on dimensions and select fields and channels
!                      specified in cfieldname(:) and isel(1:nselect)
!
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INCLUDE  'netcdf.inc'

! 1. input/output variables
!-------------------------------------------------------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
    file_nc       ! file_name

  LOGICAL, INTENT(IN)   :: l_check    ! =.true. do check on dimensions and fields

  INTEGER, INTENT(IN)   ::  &
    maxchan,maxfields      ,&         ! max number of channels, fields
    n_newcomment

  CHARACTER (LEN=*), INTENT(INOUT) :: &
    comment(1:n_newcomment),&! set of new comments to put into file
    chour_new              ,&! updated hour_of_day
    cfieldname(:)  ,&! variable name of fields to select / fields found
    cfieldtitle(:)   ! long_name of fields to select / fields found

  INTEGER, INTENT(IN)   ::  &
    nselect,isel(maxchan)           ,&! channels found/o select and their numbers
    nfields                           ! number of fields found

! TYPE header_info
!   CHARACTER(LEN=80) :: expver      ,& ! experiment id
!                        ctitle      ,& ! file title
!                        chour          ! hour in file
!   INTEGER           :: satellite   ,& ! satellite number
!                        sensor      ,& ! instrument to treat
!                        date_start  ,& ! first date in average 
!                        date_end       ! last date in average
!   LOGICAL           :: l_normalized   ! indicator for normalized fields
! END TYPE
  TYPE(header_info), INTENT(INOUT)   ::  &
    header         

! TYPE grid
!   REAL       :: rwest   ,&
!                 rnorth  ,&
!                 dlon    ,&
!                 dlat
!   INTEGER    :: nlon    ,&
!                 nlat
! END TYPE
  TYPE(grid), INTENT(IN)        ::   &
    grid_def

  INTEGER, INTENT(IN)   ::  &
    ndates                 ,&! number of dtaes in input
    dates(:)               ,&! number of dtaes in input
    num_tot(:,:)             ! number of dtaes in input

  REAL, INTENT(OUT)     ::  &
!    array(grid_def%nlon,grid_def%nlat,maxchan,maxfields)     ,&!
     array(:,:,:,:)   

! 2. Local variables
!-------------------------------------------------------------------------------
  CHARACTER(LEN=80)   ::       &
    cfield_in(maxfields)      ,&!
    cfieldt_in(maxfields)
  INTEGER       :: &
    ind_chan(maxchan)         ,&!
    varid_field(maxfields)    ,&!
    varid_fin(maxfields)      ,&!
    nfield_in                 ,&!
    i,j,jf,k,ichan            ,&!
    ierr

! 3. Variables for netCDF
!-----------------------
  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.

  INTEGER       :: &
    ncid        ,&! current file unit
    iret        ,&! return code
    ndims       ,&! # of global dimensions in netCDF file
    nvars       ,&! # of ariables in netCDF file
    natts       ,&! # of global attributes
    recdim      ,&! record dimension
    start_time  ,&!
    count_time  ,&!

    nvatts      ,&! # of attributes assoc to given var
    nvdims      ,&! # of variable dimensions
    dimsiz      ,&! array holding dimension sizes

    attype      ,&! netCDF attribute type
    attlen      ,&! attribute length
    varid       ,&! variable handle
    vartyp      ,&! netCDF variable type
    varid_chan=-1      ,&! pointer to stored channel array
    varid_t=-1         ,&! pointer to times array
    varid_ntot=-1      ,&! pointer to total number of data array
    varid_num=-1       ,&! pointer to obs
    varid_obs=-1       ,&! pointer to obs
    varid_fg_dep=-1    ,&! pointer to FG departures
    varid_an_dep=-1    ,&! pointer to analysis departures
    varid_bcor=-1      ,&! pointer to  bias cirrections
    varid_obs_rms=-1   ,&! pointer to obs
    varid_fg_rms=-1    ,&! pointer to FG departures
    varid_an_rms=-1    ,&! pointer to analysis departures
    varid_bcor_rms=-1  ,&! pointer to  bias cirrections

    varsize_t          ,&!
    varsize_lon       ,&!
    varsize_lat       ,&!
    varsize_nchan      ,&!
    ival1(maxchan)       !

  INTEGER, ALLOCATABLE    :: &
    num_tot_out(:,:)  ,&!
    start(:)    ,&! indices for start of each dimension of the 3D field arrays
    count(:)      ! size of each of the dimensionss of the 3D field arrays

  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions

  REAL   :: &
    miss_nc   ,&! miss_nc value in netCDF file
    rval1       !
  CHARACTER (LEN=31) :: &
    attnam    ,&! attribute name
    varnam    ,&! variable names
    dimnam      ! dimension names

  CHARACTER (LEN=250) :: &
    text1

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text      ! text data area

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval      ! numerical data area

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival        ! numerical data area

  REAL, ALLOCATABLE   ::  data(:,:,:)


!-------------------------------------------------------------------------------
! Begin Subroutine out_update_geo_nc
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Begin output of averages on geographical grid'

  varid_field(nfields)=-1
  ind_chan(nselect)=-1

  ierr = 0
!-------------------------------------------------------------------------------
! Section 1:  Open netCDF file and read global info
!             Get number of dimensions, variables, and read global attributes.
!             Check grid and selected channels of the field
!-------------------------------------------------------------------------------

  PRINT *,'Read global attributes of netCDF file :',file_nc

  iret = nf_open(file_nc,nf_write,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)

  DO j=1,natts
    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths

! read a global attribute
    ival1 = iundef
    rval1 = rundef
    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
      PRINT *,attnam,(text(k),k=1,attlen)
      DO k=1,attlen
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
      PRINT *,attnam,(ival(k),k=1,attlen)
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
      PRINT *,attnam,(rval(k),k=1,attlen)
      rval1=rval(1)
      deallocate(rval)
    ENDIF

! get information from header and grid definitions, check if requested
    header%l_normalized=.true.
    IF (attnam == 'satellite') THEN
       header%satellite=ival1(1)
    ELSEIF (attnam == 'sensor') THEN
       header%sensor=ival1(1)
!   ELSEIF (attnam == 'codetype' .and. codetype /= ival1(1)) THEN
!      STOP 'Wrong codetype in netCDF file'
    ELSEIF (attnam == 'expver') THEN
      WRITE(header%expver,'(a)') text1(1:attlen) 
    ELSEIF (attnam == 'title') THEN
      WRITE(header%ctitle,'(a)') text1(1:attlen) 
    ELSEIF (attnam == 'date_start') THEN
      header%date_start=ival1(1)
    ELSEIF (attnam == 'hour_of_day') THEN
      WRITE(header%chour,'(a)') text1(1:attlen)
!   ELSEIF (attnam == 'date_end') THEN
!     WRITE(cdate_end,'(i10)') ival1(1)
    ELSEIF (attnam == 'lon_west') THEN
       IF(l_check .and. grid_def%rwest /= rval1) &
          STOP 'Wrong western longitude in netCDF file grid'
    ELSEIF (attnam == 'lat_north' ) THEN
       IF(l_check .and. grid_def%rnorth /= rval1 ) &
          STOP 'Wrong northern latitude in netCDF file grid'
    ELSEIF (attnam == 'del_lon') THEN
       IF(l_check .and. grid_def%dlon /= rval1) &
          STOP 'Wrong longitude resolution in netCDF file grid'
    ELSEIF (attnam == 'del_lat') THEN
       IF(l_check .and. grid_def%dlat /= rval1) &
          STOP 'Wrong latitude resolution in netCDF file grid'
    ELSEIF (attnam == 'nlon') THEN
       IF(l_check .and. grid_def%nlon /= ival1(1)) &
          STOP 'Wrong number of longitude lines in netCDF file grid'
    ELSEIF (attnam == 'nlat') THEN
       IF(l_check .and. grid_def%nlat /= ival1(1)) &
          STOP 'Wrong number of latitude lines in netCDF file grid'
    ELSEIF (attnam == 'channels') THEN
      IF (l_check) THEN
         DO i=1,nselect
           DO k=1,attlen
              IF (isel(i) == ival1(k)) ind_chan(i) = k
           ENDDO
         ENDDO
         IF (MINVAL(ind_chan(1:nselect)) < 0) THEN
            PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
            PRINT *, 'Channels required  : ',isel(1:nselect)
            STOP 'I stop'
         ENDIF
      ENDIF
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: Get variable names, set pointers to the fields
!            Check variable types and dimensions
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read variables names, check and select the fields'

! set dimension sizes, used then for cheking that all fields have the
! same dimensions
  varsize_lon=-1
  varsize_lat=-1
  varsize_nchan=-1
  nfield_in=0

  jf=0
  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

! get pointers and dimensions of the date and geo-field arrays
    IF(varnam == 'date') THEN
       varid_t=varid  
       varsize_t=dimsiz
    ELSEIF(varnam == 'num_tot') THEN
       varid_ntot=varid
    ELSEIF(varnam /= 'lon' .and. varnam /= 'lat' .and. varnam /= 'nchan' ) THEN
      IF (nvdims /= 3 ) STOP 'Wrong number of dimension of geo arrays (1)'
      DO j=1,nvdims
         iret=nf_inq_dim(ncid,vdims(j),dimnam,dimsiz)
         IF (dimnam == 'lon' .and. j== 3) varsize_lon=dimsiz
         IF (dimnam == 'lat' .and. j== 2) varsize_lat=dimsiz
         IF (dimnam == 'nchan' .and. j== 1) varsize_nchan=dimsiz
      ENDDO
! get missing data value
      IF(varnam == 'number' ) THEN
         iret=nf_get_att_real(ncid,varid,'missing_value',miss_nc)
         PRINT *,'Missing data value from field : ',varnam,miss_nc
      ENDIF

! store info on which fields are in file and where to find them
      jf=jf+1
      cfield_in(jf)=varnam
      varid_fin(jf)=varid
      iret=nf_get_att_text(ncid,varid,'long_name',cfieldt_in(jf))
      nfield_in=nfield_in+1

    ENDIF

  ENDDO varid_loop

! check if needed fields are in file
  DO jf=1,nfields
     DO i=1,nfield_in
        IF (cfieldname(jf) == cfield_in(i)) THEN
            varid_field(jf)=varid_fin(i)
            cfieldtitle(jf)=cfieldt_in(i)
        ENDIF
     ENDDO
  ENDDO
  IF (ANY(varid_field < 0)) THEN   ! any field not found in file ?
     PRINT *, 'Not all fields found in netCDF file, please check !'
     PRINT *, 'fields required  : ',isel(1:nselect),cfieldname(1:nfields)
     STOP 'I stop'
  ENDIF

!-------------------------------------------------------------------------------
! Section 3: Write fields
!-------------------------------------------------------------------------------
! Section 3a: Add new comments / update hour comment if necessary
!-------------------------------------------------------------------------------

  IF (n_newcomment > 0) THEN
    iret = nf_redef(ncid)
    CALL check_err(iret)
    DO i=1,n_newcomment
       WRITE(text1,'(a11,i1)') 'add_comment',i
       PRINT *,'New attribute :',text1(1:12), comment(i)(1:LEN_TRIM(comment(i)))
       iret = nf_put_att_text(ncid, NF_GLOBAL, text1(1:12), &
              LEN_TRIM(comment(i)),comment(i))
     call check_err(iret)
    ENDDO
    iret = nf_enddef(ncid)
    CALL check_err(iret)
  ENDIF

  IF (chour_new /= header%chour) THEN
    iret = nf_redef(ncid)
    CALL check_err(iret)
    PRINT *,'Update hour_of_day attribute with ',chour_new
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'hour_of_day',LEN_TRIM(chour_new),&
                                                          chour_new)
    iret = nf_enddef(ncid)
    CALL check_err(iret)
  ENDIF

!-------------------------------------------------------------------------------
! Section 3a: Update fields of dates and total number of data per date
!-------------------------------------------------------------------------------
  PRINT *,'Update fields of dates and total number of data per date'
  ALLOCATE (start(1))
  ALLOCATE (count(1))
  start(1)=1
  count(1)=ndates

  iret = nf_put_vara_int(ncid,varid_t,start,count,dates)
  call check_err(iret)

  DEALLOCATE (start)
  DEALLOCATE (count)

  IF (varid_ntot /= -1) THEN
    ALLOCATE (start(2))
    ALLOCATE (count(2))
    start(1)=1
    count(1)=varsize_nchan
    start(2)=1
    count(2)=ndates
  
    ALLOCATE (num_tot_out(varsize_nchan,ndates))
  
    num_tot_out(1:varsize_nchan,1:ndates) = num_tot(1:varsize_nchan,1:ndates)
  
    iret=nf_put_vara_int(ncid,varid_ntot,start,count,num_tot_out)
    call check_err(iret)
  
    DEALLOCATE (num_tot_out)
    DEALLOCATE (start)
    DEALLOCATE (count)
  ENDIF

!-------------------------------------------------------------------------------
! Section 3b: Update geo-fields (3 dimensions, fixed, can be flexible if needed)
!-------------------------------------------------------------------------------
  ALLOCATE (start(3))
  ALLOCATE (count(3))
  start(1)=1
  start(2)=1
  start(3)=1
  count(1)=nselect
  count(2)=grid_def%nlat
  count(3)=grid_def%nlon

  ALLOCATE (data(nselect,grid_def%nlat,grid_def%nlon))

! write all channels of all fields 
  DO jf=1,nfields

     DO ichan=1,nselect
!     PRINT *,'   selected channel indices:',ichan,isel(ichan),ind_chan(ichan)
      DO i=1,grid_def%nlat
        data(ind_chan(ichan),i,1:grid_def%nlon) = array(1:grid_def%nlon,i,ichan,jf)
      ENDDO
     ENDDO

     PRINT *,'Write field: ',TRIM(cfieldname(jf)),varid_field(jf)
     iret=nf_put_vara_real(ncid, varid_field(jf), start, count, data)
     call check_err(iret)

  ENDDO

  iret = nf_close(ncid)

!-------------------------------------------------------------------------------
END SUBROUTINE out_update_geo_nc

! Subroutine for errors
!-------------------------------------------------------------------------------
SUBROUTINE check_err(iret)
  INTEGER iret
  INCLUDE 'netcdf.inc'
  IF (iret /= NF_NOERR) THEN
    print *, nf_strerror(iret)
    STOP
  ENDIF
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE check_err

SUBROUTINE init_sat_info(mode,class_sat,satellite,sensor,&
                         nchan,cname_sat,cname_instr)
!-------------------------------------------------------------------------------
!  Define variables that depend on the satellite and instrument name, 
!   type of satellite/data. (see also init_files_sat_info in mod_sat_monitor.f90)
!
!  output :
!      nchan is set here to maximal number of channels (i.e. nchan=3 for winds)
!
! Author : Christina K"opken, stc@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010802  Christina K"opken
!            20030227  Lueder v. Bremen  Allow MODIS Aqua Satid (=784) for AMVs
!                                        cname_sat, cname_instr LEN=8 --> LEN=16
!-------------------------------------------------------------------------------
IMPLICIT NONE

  CHARACTER (LEN=*), INTENT(IN)  :: &
    mode, class_sat

  INTEGER, INTENT(IN)     :: &
    satellite      ,&!
    sensor           !

  CHARACTER (LEN=16), INTENT(OUT)   :: &
    cname_sat      ,&! name of satellite
    cname_instr      ! name of satellite instrument

  INTEGER, INTENT(OUT)    ::   &
!   nobs      ,&! maximal number of channels/levels in a set of measurements
    nchan       ! maximal number of channels/levels to be monitored
  INTEGER                 ::   &
    nobs        ! maximal number of channels/levels in a set of measurements

  INTEGER, PARAMETER  :: mxcomp_method = 5
  CHARACTER(LEN=8), DIMENSION(0:mxcomp_method), PARAMETER :: amv_comp_method =&
      (/'WVCL    ','IR      ','VIS     ','WVMIX   ','COM_CHAN','WVMV    ' /)

  INTEGER:: IDCHANNEL_PER_METHOD, IMETHOD
  CHARACTER(LEN=4)::CHIDCHANNEL_PER_METHOD

! lists of satellite series names and 'real-life' satellite numbers
!------------------------------------------------------------------
  INTEGER      :: &
    i,index          ,&
    isat_num(2,1000) 
  CHARACTER(LEN=7)    :: &
    csat_num(2,1000) 

!               Real - life numbers           IFS number
!               OD/RD          E4
!---------------------------------------------------------------
  DATA isat_num/1              ,1			,& ! 1       ERS-1
                2              ,2			,& ! 2       ERS-2
                47*-9          ,47*-9                   ,& ! 3-49
                3              ,3                       ,& ! 50      METEOSAT
                4              ,4                       ,& ! 51      METEOSAT
                5              ,5			,& ! 52      METEOSAT
                6              ,6			,& ! 53      METEOSAT
                7              ,7			,& ! 54      METEOSAT
                8              ,8			,& ! 55      METEOSAT
                9              ,9			,& ! 56      METEOSAT
                10             ,10			,& ! 57      METEOSAT
                11             ,11			,& ! 58      METEOSAT
                2              ,2                       ,& ! 59      METEOSAT
                1              ,1			,& ! 60      ENVISAT
                10*-9          ,10*-9                   ,& ! 61-70
                1              ,1                       ,& ! 71      MSG
                2              ,2                       ,& ! 72      MSG
                3              ,3                       ,& ! 73      MSG
                4              ,4                       ,& ! 74      MSG
                45*-9          ,45*-9                   ,& ! 75-119
                1              ,1                       ,& ! 120     ADEOS
                31*-9          ,31*-9                   ,& ! 121-151
                5              ,5                       ,& ! 152     GMS
                18*-9          ,18*-9                   ,& ! 153-170
                1              ,1           ,& ! 171     MTSAT
                28*-9          ,28*-9                   ,& ! 172-199
                -9             ,8			,& ! 200     NOAA
                11             ,9			,& ! 201     NOAA
                -9             ,10			,& ! 202     NOAA
                -9             ,11			,& ! 203     NOAA
                -9             ,12			,& ! 204     NOAA
                14             ,14			,& ! 205
                15             ,15			,& ! 206
                16             ,16			,& ! 207
                17             ,17                      ,& ! 208
                18             ,18                      ,& ! 209
                31*-9          ,31*-9                   ,& ! 210-240
                -9             ,8 			,& ! 241     DMSP
                -9             ,-9			,& ! 242     DMSP
                -9             ,10			,& ! 243     DMSP
                -9             ,11			,& ! 244     DMSP
                -9             ,-9			,& ! 245     DMSP
                13             ,13			,& ! 246     DMSP
                14             ,14			,& ! 247     DMSP
                15             ,15			,& ! 248     DMSP
                -9             ,-9                      ,& ! 249
                6              ,6                       ,& ! 250     GOES
                7              ,7                       ,& ! 251     GOES
                8              ,8                       ,& ! 252     GOES
                9              ,9                       ,& ! 253     GOES
                10             ,10                      ,& ! 254     GOES
                11             ,11                      ,& ! 255     GOES
                12             ,12                      ,& ! 256     GOES
                44*-9          ,44*-9                   ,& ! 257-300
                20*-9          ,20*-9		        ,& ! 301-320
                3              ,3      	                ,& ! 321     METEOR  
                79*-9          ,79*-9		        ,& ! 322-400
                300*-9         ,300*-9		        ,& ! 401-700
                -9             ,-9			,& ! 701
                -9             ,2 			,& ! 702	NOAA
                -9             ,3 			,& ! 703	NOAA
                -9             ,4 			,& ! 704	NOAA
                -9             ,5 			,& ! 705	NOAA
                -9             ,6 			,& ! 706	NOAA
                -9             ,7 			,& ! 707	NOAA
                55*-9          ,55*-9		        ,& ! 708-762
                3              ,3			,& ! 763    NIMBUS
                4              ,4			,& ! 764    NIMBUS
                5              ,5			,& ! 765    NIMBUS
                6              ,6			,& ! 766    NIMBUS
                7              ,7			,& ! 767    NIMBUS
                233*-9		   ,233*-9/	       ! 768-1000

!               Real - life series name       IFS number
!---------------------------------------------------------------
  DATA csat_num/'ERS'          ,'ERS'       ,& ! 1       ERS-1
                'ERS'          ,'ERS'       ,& ! 2       ERS-2
                47*'-9'        ,47*'-9'     ,& ! 3-49
                'MET'          ,'MET'       ,& ! 50      METEOSAT
                'MET'          ,'MET'       ,& ! 51      METEOSAT
                'MET'          ,'MET'       ,& ! 52      METEOSAT
                'MET'          ,'MET'       ,& ! 53      METEOSAT
                'MET'          ,'MET'       ,& ! 54      METEOSAT
                'MET'          ,'MET'       ,& ! 55      METEOSAT
                'MET'          ,'MET'       ,& ! 56      METEOSAT
                'MET'          ,'MET'       ,& ! 57      METEOSAT
                'MET'          ,'MET'       ,& ! 58      METEOSAT
                'MET'          ,'MET'       ,& ! 59      METEOSAT
                'ENVISAT'      ,'ENVISAT'   ,& ! 60      ENVISAT
                10*'-9'        ,10*'-9'     ,& ! 61-70
                'MSG'          ,'MSG'       ,& ! 71      MSG
                'MSG'          ,'MSG'       ,& ! 72      MSG
                'MSG'          ,'MSG'       ,& ! 73      MSG
                'MSG'          ,'MSG'       ,& ! 74      MSG
                45*'-9'        ,45*'-9'     ,& ! 75-119
                'ADEOS'        ,'ADEOS'     ,& ! 120     ADEOS
                31*'-9'        ,31*'-9'     ,& ! 121-151
                'GMS'          ,'GMS'       ,& ! 152     GMS
                18*'-9'        , 18*'-9'    ,& ! 153-170
                'MTSAT'        ,'MTSAT'     ,& ! 171     MTSAT
                28*'-9'        , 28*'-9'    ,& ! 172-199
                '-9'           ,'NOAA'      ,& ! 200     NOAA
                'NOAA'         ,'NOAA'      ,& ! 201     NOAA
                '-9'           ,'NOAA'      ,& ! 202     NOAA
                '-9'           ,'NOAA'      ,& ! 203     NOAA
                '-9'           ,'NOAA'      ,& ! 204     NOAA
                'NOAA'         ,'NOAA'      ,& ! 205
                'NOAA'         ,'NOAA'      ,& ! 206
                'NOAA'         ,'NOAA'      ,& ! 207
                'NOAA'         ,'NOAA'      ,& ! 208
                'NOAA'         ,'NOAA'      ,& ! 209
                31*'-9'        ,31*'-9'     ,& ! 210-240
                '-9'           ,'DMSP'      ,& ! 241     DMSP
                '-9'           ,'DMSP'      ,& ! 242     DMSP
                '-9'           ,'DMSP'      ,& ! 243     DMSP
                '-9'           ,'DMSP'      ,& ! 244     DMSP
                '-9'           ,'-9'        ,& ! 245     DMSP
                'DMSP'         ,'DMSP'      ,& ! 246     DMSP
                'DMSP'         ,'DMSP'      ,& ! 247
                'DMSP'         ,'DMSP'      ,& ! 248
                '-9'           ,'-9'        ,& ! 249
                'GOES'         ,'GOES'      ,& ! 250     GOES
                'GOES'         ,'GOES'      ,& ! 251     GOES
                'GOES'         ,'GOES'      ,& ! 252     GOES
                'GOES'         ,'GOES'      ,& ! 253     GOES
                'GOES'         ,'GOES'      ,& ! 254     GOES
                'GOES'         ,'GOES'      ,& ! 255     GOES
                'GOES'         ,'GOES'      ,& ! 256     GOES
                44*'-9'        ,44*'-9'     ,& ! 249-300
                20*'-9'        ,20*'-9'     ,& ! 301-320
                'METEOR'       ,'METEOR'    ,& ! 321
                79*'-9'        ,79*'-9'     ,& ! 322-400
                300*'-9'       ,300*'-9'    ,& ! 401-700
                '-9'           ,'-9'        ,& ! 701
                '-9'           ,'NOAA'      ,& ! 702    NOAA
                '-9'           ,'NOAA'      ,& ! 703    NOAA
                '-9'           ,'NOAA'      ,& ! 704    NOAA
                '-9'           ,'NOAA'      ,& ! 705    NOAA
                '-9'           ,'NOAA'      ,& ! 706    NOAA
                '-9'           ,'NOAA'      ,& ! 707    NOAA
                '-9'           ,'TIROS-N'   ,& ! 708    TIROS-N
                54*'-9'        ,54*'-9'     ,& ! 708-762
                'NIMBUS'       ,'NIMBUS'    ,& ! 763
                'NIMBUS'       ,'NIMBUS'    ,& ! 764
                'NIMBUS'       ,'NIMBUS'    ,& ! 765
                'NIMBUS'       ,'NIMBUS'    ,& ! 766
                'NIMBUS'       ,'NIMBUS'    ,& ! 767
                233*'-9'       ,233*'-9'/      ! 768-1000

!-------------------------------------------------------------------------------
! Begin Subroutine init_sat_info
!-------------------------------------------------------------------------------
! Section 1: Set variables characterizing the current satellite/instrument
!-------------------------------------------------------------------------------

  IF(class_sat == 'e4') index=2
  IF(class_sat == 'rd') index=1
  IF(class_sat == 'od') index=1

!-------------------------------------------------------------------------------
! Section 1.1: Set number of levels/channels as given by instrument
!-------------------------------------------------------------------------------
  IF(      TRIM(mode) == 'amv_speed' .OR. TRIM(mode) == 'amv_dir'  &
      .OR. TRIM(mode) == 'amv_u'     .OR. TRIM(mode) == 'amv_v'    &
      .OR. TRIM(mode) == 'amv_vd' ) THEN
      nobs=1
!     IF ( ALL(pres_t == rundef) .OR. ALL(pres_b == rundef) ) THEN
        nchan = 3
!     ELSE
!       nchan = COUNT( pres_t /= rundef .AND. pres_b /= rundef )
!     ENDIF
      SELECT CASE (satellite)
      CASE (52,53,54,55,56,57,58,71,72,73,74,171,252,253,254,256,152)  ! BUFR-satids
          WRITE(cname_sat,'(a4,a1,i2)') &
            TRIM(csat_num(index,satellite)),'-',isat_num(index,satellite)
      CASE (105,125,145)                              ! IFS-invented satids
        cname_sat = 'GMS-5'
      CASE (272,292)
        cname_sat = 'GOES-8'
      CASE (273,293)
        cname_sat = 'GOES-9'
      CASE (274,294)
        cname_sat = 'GOES-10'
      CASE (276,296)
        cname_sat = 'GOES-12'
      CASE (783)
        cname_sat = 'MODIS (TERRA)'
      CASE (784)
        cname_sat = 'MODIS (AQUA)'
      CASE DEFAULT
        PRINT*, 'Unimplemented satellite for mode '//TRIM(mode)
        STOP
      END SELECT

      IDCHANNEL_PER_METHOD=sensor/100
      IMETHOD=MOD(sensor,100)

      IF (IMETHOD >=0 .AND. IMETHOD <= mxcomp_method) THEN
         CHIDCHANNEL_PER_METHOD=''
         IF(IDCHANNEL_PER_METHOD == 0) THEN
            cname_instr=amv_comp_method(IMETHOD)
         ELSEIF(IDCHANNEL_PER_METHOD > 0 .AND. IDCHANNEL_PER_METHOD <= 9) THEN
            WRITE(CHIDCHANNEL_PER_METHOD,'(I1)') IDCHANNEL_PER_METHOD
            cname_instr=TRIM(amv_comp_method(IMETHOD))//' ch.'//TRIM(CHIDCHANNEL_PER_METHOD)
         ELSE
            PRINT*, 'init_sat_info_files: Unimplemented channel identifier (',&
            IDCHANNEL_PER_METHOD,') given by computational method (',&
            sensor,') for '//TRIM(mode)
            CALL EXIT(1)
         ENDIF
      ELSE
        PRINT*, 'Unimplemented computational method for '//TRIM(mode)
        STOP
      END IF
  ELSEIF (TRIM(mode) == 'geos') THEN
    nchan=2
    nobs=2
    WRITE(cname_sat,'(a3,a1,i2)') &
          TRIM(csat_num(index,satellite)),'-',isat_num(index,satellite)
    cname_instr='CSR'
  ELSEIF (TRIM(mode) == 'noaa' .OR. TRIM(mode) == 'ears') THEN
    WRITE(cname_sat,'(a4,a1,i2)') &
          TRIM(csat_num(index,satellite)),'-',isat_num(index,satellite)
    SELECT CASE (sensor)
    CASE(0)
      cname_instr='HIRS'
      nchan=19
      nobs=19
    CASE(1)
      cname_instr='MSU'
      nchan=4
      nobs=4
    CASE(2)
      cname_instr='SSU'
      nchan=3
      nobs=3
    CASE(3)
      cname_instr='AMSU-A'
      nchan=15
      nobs=15
    CASE(4)
      IF(satellite == 209) THEN
        cname_instr='MHS'
      ELSE
        cname_instr='AMSU-B'
      ENDIF
      nchan=5
      nobs=5
    CASE DEFAULT
      PRINT*, 'Unimplemented sensor for mode '//TRIM(mode)
      STOP
    END SELECT
  ELSEIF (TRIM(mode) == 'dmsp') THEN
    WRITE(cname_sat,'(a5,i2)') &
          TRIM(csat_num(index,satellite)),'-',isat_num(index,satellite)
    SELECT CASE (sensor)
    CASE(6)
      cname_instr='SSM/I'
      nchan=7
      nobs=7
    CASE DEFAULT
      PRINT*, 'Unimplemented sensor for mode '//TRIM(mode)
      STOP
    END SELECT
  ELSEIF (TRIM(mode) == 'o3') THEN
    WRITE(cname_sat,'(a5,i2)') &
          TRIM(csat_num(index,satellite)),'-',isat_num(index,satellite)
    SELECT CASE(sensor)
    CASE(624)
      cname_instr='SBUV'
      nchan=6
      nobs=6
    CASE(431)
      cname_instr='TOMS'
      nchan=1
      nobs=1
    CASE(170)
      cname_instr='GOME'
      nchan=1
      nobs=1
    CASE(161)
      cname_instr='MIPAS'
      nchan=16
      nobs=16
!   CASE(172)
!      cname_instr='GOMOS'
!      nchan=???
!      nobs=???
    CASE(175)
      cname_instr='SCIAMACHY'
      nchan=1
      nobs=1
    CASE DEFAULT
      PRINT*, 'Unimplemented sensor for mode '//TRIM(mode)
      STOP
    END SELECT
  ENDIF

  IF (cname_sat == '-9') THEN
     PRINT*, 'Unimplemented satellite :',satellite
     STOP
  ENDIF

  PRINT*,'INIT_SAT_INFO: cname_sat ',cname_sat
  PRINT*,'INIT_SAT_INFO: cname_instr ',cname_instr

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE init_sat_info

END PROGRAM sat_add_geo

