SUBROUTINE merge_ifs(infile,nreadkey,intpgeo,outgeo,allfld,seamap)
 
 !
 ! Interpolation of IFS SST/SIC
 !
 ! Ulf Andrae, SMHI 2017
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : glist,lgribprint,lgribinfo,soft_check_key, &
                              init_grib_api_key,print_grib_api_key
 USE interpol,         ONLY : setup_interpol,setup_weights,interpolate,  &
                              int_print,missing_data
 USE namelist_control, ONLY : order,printlev,rmisval,adjust_sst_under_ice
 USE konstants,        ONLY : eps
 USE grib_api,         ONLY : grib_close_file,grib_new_from_index,grib_get

 IMPLICIT NONE

 INTEGER, PARAMETER :: nifskey=4

 ! Input
 CHARACTER(LEN=*),   INTENT(IN)    :: infile
 INTEGER(KIND=jpim), INTENT(IN)    :: nreadkey
 TYPE (geometry),    INTENT(IN)    :: intpgeo,outgeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 LOGICAL,            INTENT(IN)    :: seamap(intpgeo%nlon,intpgeo%nlat)

 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,iret,  &
            ksst,kice,kts,klsm,      &
            mr,gid,igrib,            &
            fillpoint(2),marstype,   &
            nmiss

 REAL(KIND=jprb)   :: wx,wy,fmin,fmax,fmean,fstd

 REAL(KIND=jprb), ALLOCATABLE :: fullfld(:,:,:),rdum(:,:),ifsfld(:,:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:), mask1(:,:),mask2(:,:)

 LOGICAL :: lwrap = .FALSE.
 LOGICAL :: sst_is_lsm

 TYPE (grib_api_key) :: ifskey(nifskey),key
 TYPE (geometry) :: ingeo,filegeo

 ! ----------------------------------------------------------------


 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 gid = -1

 WRITE(6,*)
 WRITE(6,'(A)')'This is the ECMWF SST converter'
 WRITE(6,'(2A)')'Open:',TRIM(infile)

 CALL gropen(gid,infile)

 ! Copy geometric information
 ingeo   = glist(gid)%geo
 filegeo = glist(gid)%geo

 IF ( ingeo%gridtype == 'regular_ll' ) THEN

    !
    ! Check if this is an wrap around field
    !
    ! make it between [-180,180]
    !

    wx = ingeo%west - ingeo%dlon
    IF ( wx >  180._jprb ) wx = wx - 360._jprb
    IF ( wx < -180._jprb ) wx = wx + 360._jprb
    wy = ingeo%east
    IF ( wy >  180._jprb ) wy = wy - 360._jprb
    IF ( wy < -180._jprb ) wy = wy + 360._jprb

    IF ( ABS(wx-wy) < 1.e-3_jprb ) THEN

      WRITE(6,*)'This is a wrap around field'
      WRITE(6,*)'Old geometry'
      CALL print_geo(ingeo)

      !
      ! Add one column at each end 
      !

      lwrap      = .TRUE.
      i = 4
      ingeo%nlon = ingeo%nlon + i
      ingeo%east = ingeo%east + (i/2)*ingeo%dlon
      ingeo%west = ingeo%west - (i/2)*ingeo%dlon

      !
      ! Make sure ingeo%west < ingeo%east
      !

      IF ( ingeo%west > ingeo%east ) THEN
        ingeo%west = ingeo%west - 360._jprb
        ingeo%east = ingeo%east - 360._jprb
      ENDIF

      WRITE(6,*)'New geometry'
      CALL print_geo(ingeo)
      WRITE(6,*)

    ENDIF

 ENDIF

 !
 ! Allocate and initialize fields
 !

 ALLOCATE(fullfld(ingeo%nlon,ingeo%nlat,nifskey),    &
           ifsfld(outgeo%nlon,outgeo%nlat,nifskey))

  ifsfld = 0._jprb
 fullfld = 0._jprb

 !
 ! Read ECMWF SST, SIC
 !

 CALL init_grib_api_key(nifskey,ifskey)

 ifskey(1:4)%shortname = (/'ci ','sst','skt','lsm'/)
 ifskey(1:4)%levtype   = 'surface'
 ifskey(1:4)%level     = 0
 ifskey(1:4)%nnn       = 0
 ifskey(1:4)%tri       = 1
 ifskey(1:4)%endstep   = (/-1,-1,-1,0/)
 ifskey(1:4)%pos       = -1

 kice=1
 ksst=2
  kts=3
 klsm=4

 DO j = 1,nifskey

    !
    ! Read from file
    !
    key = ifskey(j)

    IF ( key%endstep == -1 ) THEN
      key%endstep = 0
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos == -1 ) THEN
        key%tri = 0
        CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      ENDIF
    ENDIF

    IF ( key%pos == -1 ) THEN
      CALL soft_check_key(ifskey(j),glist(gid)%key,glist(gid)%nkey)
      IF ( ifskey(j)%pos == -1 ) THEN
        ifskey(j)%tri = 0
        CALL soft_check_key(ifskey(j),glist(gid)%key,glist(gid)%nkey)
      ENDIF
    ELSE
      ifskey(j)=key
    ENDIF
    CALL gread(gid,filegeo%nlon,filegeo%nlat,ifskey(j),  &
               fullfld(1:filegeo%nlon,1:filegeo%nlat,j))

    IF ( ifskey(j)%pos == -1 .OR. ifskey(j)%pos == -99 ) THEN
      CALL print_grib_api_key('Could not find:',ifskey(j))
      IF ( klsm == j ) THEN
        klsm = -1
      ELSE
        CALL abort
      ENDIF
    ENDIF

    IF ( lwrap ) CALL wrap_field(filegeo,ingeo,nifskey,j,fullfld)

    IF ( ksst == j ) THEN
      ! If SST is from an analysis we can use it as LSM
      CALL select_grib_field(gid,ifskey(j)%pos)
      CALL grib_new_from_index(glist(gid)%idx,igrib,iret)
      CALL grib_get(igrib,'marsType',marstype)
      sst_is_lsm = ( marstype == 2 )
    ENDIF

 ENDDO

 CALL grib_close_file(glist(gid)%unit,iret)

 !
 ! Setup interpolation
 !

 IF (printlev > 1 ) THEN
    WRITE(6,*)
    WRITE(6,*)'Prepare for interpolation'
    WRITE(6,*)
 ENDIF

 ! Setup the interpolation weights
 order=1
 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
 CALL setup_interpol(ingeo,intpgeo)
 
 DO j=1,nifskey

    IF ( j == klsm ) CYCLE

    WRITE(6,*)'Interpolate ',ifskey(j)%shortname
    IF (j == kts) THEN
      ltmp = .TRUE.
    ELSE
      IF ( klsm /= -1 .AND. .NOT. sst_is_lsm) THEN
        WRITE(6,*) 'Define interpolation mask from lsm'
        ltmp = (     fullfld(1:ingeo%nlon,1:ingeo%nlat,klsm) <= 0.1_jprb )
      ELSE
        WRITE(6,*) 'Define interpolation mask from SST missing values over land'
        ltmp = ( ABS(fullfld(1:ingeo%nlon,1:ingeo%nlat,ksst)-rmisval) > eps )
      ENDIF
    ENDIF

    int_print = printlev
    CALL setup_weights(order,intpgeo,ingeo,ltmp)

    FMIN = MINVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMAX = MAXVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMEAN = SUM(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))/  &
          FLOAT(ingeo%nlon*ingeo%nlat)
    WRITE(6,*)'Before interpolation'
    WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

    ifsfld(:,:,j) = missing_data 
    CALL interpolate(order,                      &
                  ingeo%nlon, ingeo%nlat,fullfld(:,:,j), &
                  intpgeo%nlon,intpgeo%nlat,             &
                  ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

    FMIN = MINVAL(ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    FMAX = MAXVAL(ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    FMEAN = SUM(ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,j))/  &
          FLOAT(intpgeo%nlon*intpgeo%nlat)
    WRITE(6,*)'After interpolation'
    WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

 ENDDO

 DEALLOCATE(ltmp,fullfld)

 !
 ! Replace SST values < 272.16 with surface temperature 
 ! This is to have more realistic temperatures over ice 
 !

 IF ( adjust_sst_under_ice ) THEN
  WHERE( ABS(ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst)-missing_data) > 1._jprb .AND. &
             ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst) < 272.16_jprb )
             ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst) = &
             ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,kts ) 
  END WHERE
 ENDIF

 CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
                    ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst),&
                    missing_data,.TRUE.,&
                    fmin,fmean,fmax,fstd,nmiss)

 WRITE(6,*)'After repl. with Ts over ice, ksst =', ksst
 WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

 ! Fill SST field along coast

 fillpoint = (/kice,ksst/)
 ALLOCATE(rdum(intpgeo%nlon,intpgeo%nlat), &
         mask1(intpgeo%nlon,intpgeo%nlat), &
         mask2(intpgeo%nlon,intpgeo%nlat))

 mr = -1
 WRITE(6,*) 'Call fill_missing to fill data gaps, mr<0 ==> fill all gaps'
 WRITE(6,*) 'Max radius to search for valid data points: mr =', mr        

 DO j=1,2

   jj = fillpoint(j)
   WRITE(6,*)'Fill missing data for ',ifskey(jj)%shortname

   ! Mask 1 tells you where you have your missing data
   ! Mask 2 tells which data you can use when searching

   mask1 = .TRUE.
   mask2 = .FALSE.
   WHERE( ABS(ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,jj)-missing_data) < 1._jprb .AND. seamap )
     mask1 = .FALSE.
   ENDWHERE
   WHERE( ABS(ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,jj)-missing_data) > 1._jprb )
     mask2 = .TRUE.
   ENDWHERE

   CALL fill_missing(intpgeo%nlon,intpgeo%nlat,mr,                           &
                     mask1,mask2,ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,jj),   &
                     rdum,.FALSE.,1.0_jprb,.TRUE.,1)

   WHERE( .NOT. seamap ) 
     ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,jj) = missing_data
   ENDWHERE

   CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
                      ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,jj),&
                      missing_data,.TRUE.,&
                      fmin,fmean,fmax,fstd,nmiss)

   WRITE(6,*)'After filling missing data'
   WRITE(6,*)' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax

 ENDDO

 allfld(:,:,1:2) = ifsfld(:,:,1:2)

 DEALLOCATE(mask1,mask2)
 DEALLOCATE(rdum,ifsfld)

 RETURN

END SUBROUTINE merge_ifs
