SUBROUTINE merge_ifs(infile,nreadkey,intpgeo,outgeo,allfld,seamap)
 
 !
 ! Interpolation of IFS SST/SIC
 !
 ! Ulf Andrae, SMHI 2017, 2025
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : glist,lgribprint,lgribinfo,soft_check_key, &
                              init_grib_api_key,print_grib_api_key
 USE interpol,         ONLY : setup_interpol,setup_weights,interpolate,  &
                              int_print,set_interpol_misval,missing_data,&
                              ii_0,jj_0,inside
 USE namelist_control, ONLY : order,printlev,rmisval,                    &
                              adjust_sst_under_ice,sst_is_lsm,bdmember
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

 INTEGER(KIND=jpim) :: i,j,k,iret,   &
            ksst,kice,kts,klsm,      &
            mr,gid,igrib,            &
            fillpoint(2),marstype,   &
            nmiss

 REAL(KIND=jprb)   :: wx,wy,fmin,fmax,fmean,fstd

 REAL(KIND=jprb), ALLOCATABLE :: fullfld(:,:,:),ifsfld(:,:,:),extfld(:,:), &
                                 rdum(:,:),rdum2(:,:)

 LOGICAL, ALLOCATABLE, TARGET :: all_interpolation_masks(:,:,:)
 LOGICAL, ALLOCATABLE :: valid_points(:,:), &
                         valid_points_host(:,:), vph_copy(:,:)

 LOGICAL :: lwrap = .FALSE.
 LOGICAL, POINTER :: interpolation_mask(:,:) => NULL()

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

 ALLOCATE(fullfld( ingeo%nlon, ingeo%nlat,nifskey),    &
           ifsfld(outgeo%nlon,outgeo%nlat,nifskey))

  ifsfld = 0._jprb
 fullfld = 0._jprb

 !
 ! Read ECMWF SST, SIC
 !

 CALL init_grib_api_key(nifskey,ifskey)

 ifskey(1:4)%shortname = (/'ci ','sst','skt','lsm'/)
 ifskey(1:4)%levtype   = 'surface'
 ifskey(1:4)%level     =  0
 ifskey(1:4)%nnn       =  0
 ifskey(1:4)%tri       = -1
 ifskey(1:4)%endstep   = -1
 ifskey(1:4)%pos       = -1
 ifskey(1:4)%member    = bdmember

 kice=1
 ksst=2
  kts=3
 klsm=4

 DO k = 1,nifskey

    !
    ! Read from file
    !
    key = ifskey(k)
    CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
    CALL gread(gid,filegeo%nlon,filegeo%nlat,key, &
               fullfld(1:filegeo%nlon,1:filegeo%nlat,k))

    IF ( key%pos == -1 .OR. key%pos == -99 ) THEN
      CALL print_grib_api_key('Could not find:',key)
      IF ( klsm == k ) THEN
        klsm = -1
      ELSE
        CALL abort
      ENDIF
    ENDIF

    IF ( lwrap ) CALL wrap_field(filegeo,ingeo,nifskey,k,fullfld)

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

 ALLOCATE(all_interpolation_masks(ingeo%nlon,ingeo%nlat,nifskey), &
          valid_points(intpgeo%nlon,intpgeo%nlat), &
          valid_points_host(ingeo%nlon,ingeo%nlat), &
          vph_copy(ingeo%nlon,ingeo%nlat), &
          rdum(intpgeo%nlon,intpgeo%nlat), &
          rdum2(ingeo%nlon,ingeo%nlat), &
          extfld(ingeo%nlon,ingeo%nlat))

 ! Setup the interpolation
 CALL set_interpol_misval(rmisval)
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(0,intpgeo,ingeo)
 order=1

 ! Determine interpolation masks
 all_interpolation_masks(:,:,kts) = .TRUE.
 interpolation_mask => all_interpolation_masks(:,:,ksst)
 valid_points_host = ((fullfld(1:ingeo%nlon,1:ingeo%nlat,ksst)-rmisval) > eps )
 iret = 0
 IF ( TRIM(sst_is_lsm) == 'auto' ) THEN
   IF ( .NOT. ALL(valid_points_host) ) THEN
     interpolation_mask = valid_points_host
     WRITE(6,*) 'Define interpolation mask from SST missing values over land'
   ELSEIF ( klsm /= -1 ) THEN
     WRITE(6,*) 'Define sst/ci interpolation mask from lsm'
     interpolation_mask = ( fullfld(1:ingeo%nlon,1:ingeo%nlat,klsm) <= 0.1_jprb )
   ELSE
     WRITE(6,*)'Cannot determine LSM from SST or LSM'
     iret = -1
   ENDIF
 ELSEIF ( TRIM(sst_is_lsm) == 'lsm' ) THEN
   IF ( klsm /= -1 ) THEN
     interpolation_mask = ( fullfld(1:ingeo%nlon,1:ingeo%nlat,klsm) <= 0.1_jprb )
     IF ( .NOT. ALL(valid_points_host) ) THEN
       IF ( ANY( interpolation_mask .NEQV. valid_points_host ) ) THEN
         WRITE(6,*)'LSM and SST is not consistent'
         iret = -1
       ELSE
         WRITE(6,*) 'Define sst/ci interpolation mask from lsm'
       ENDIF
     ENDIF
   ELSE
     WRITE(6,*)'Cannot determine LSM from LSM'
     iret = -1
   ENDIF
 ELSEIF ( TRIM(sst_is_lsm) == 'sst' ) THEN
   IF ( .NOT. ALL(valid_points_host) ) THEN
     interpolation_mask = valid_points_host
     WRITE(6,*)'Define interpolation mask from SST missing values over land'
   ELSE
     WRITE(6,*)'SST has no missing values, cannot be used as LSM'
     iret = -1
   ENDIF
 ELSE
   WRITE(6,*)'Not av valid option for sst_is_lsm:',TRIM(sst_is_lsm)
   WRITE(6,*)'Valid options are: "auto", "sst", "lsm"'
   CALL abort
 ENDIF

 IF ( iret == -1 ) THEN
   WRITE(6,*) 'Impossible to determine an interpolation mask'
   WRITE(6,*) 'sst_is_lsm:',sst_is_lsm
   WRITE(6,*) 'klsm:',klsm
   CALL abort
 ENDIF

 all_interpolation_masks(:,:,kice) = all_interpolation_masks(:,:,ksst)

 DO k=1,nifskey

   IF ( k == klsm ) CYCLE
   WRITE(6,*)'Interpolate ',ifskey(k)%shortname
   interpolation_mask => all_interpolation_masks(:,:,k)

   extfld(:,:) = fullfld(:,:,k)
   CALL calc_fld_stat(ingeo%nlon,ingeo%nlat, &
                      extfld(1:ingeo%nlon,1:ingeo%nlat), &
                      rmisval,.TRUE., &
                      fmin,fmean,fmax,fstd,nmiss)

   WRITE(6,*)'Before interpolation'
   WRITE(6,'(3(A9,1X,f8.4))')' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax

   IF (k == ksst .OR. k == kice ) THEN
     CALL setup_weights(order,intpgeo,ingeo,interpolation_mask)
     valid_points = .TRUE.
     WHERE ( seamap .AND. .NOT. inside )
       valid_points = .FALSE.
     ENDWHERE

     IF (.NOT. ALL(valid_points)) THEN

      ! Fill missing point by extrapolating in the host grid
      WRITE(6,*)'Fill missing data in host grid'

      mr = -1
      valid_points_host = .TRUE.
      DO j=1,intpgeo%nlat
        DO i=1,intpgeo%nlon
          IF ( .NOT. valid_points(i,j) ) THEN
            valid_points_host(ii_0(i,j),jj_0(i,j)) = .FALSE.
          ENDIF
        ENDDO
      ENDDO
      vph_copy = valid_points_host
      CALL fill_missing(ingeo%nlon,ingeo%nlat,mr,                           &
                        valid_points_host,interpolation_mask,extfld, &
                        rdum2,.FALSE.,1.0_jprb,.TRUE.,1)
     
      WHERE ( valid_points_host .NEQV. vph_copy ) interpolation_mask = .TRUE.

     ENDIF
   ENDIF

   CALL setup_weights(order,intpgeo,ingeo,interpolation_mask)
   ifsfld(:,:,k) = missing_data 
   CALL interpolate(order,                     &
        ingeo%nlon, ingeo%nlat,extfld,         &
        intpgeo%nlon,intpgeo%nlat,             &
        ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,k))

   ! Mask out land points
   WHERE( .NOT. seamap ) 
     ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,k) = missing_data
   ENDWHERE

   CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
                      ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,k),&
                      missing_data,.TRUE.,&
                      fmin,fmean,fmax,fstd,nmiss)

   WRITE(6,*)'After interpolation'
   WRITE(6,'(3(A9,1X,f8.4))')' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax

 ENDDO

 DEALLOCATE(all_interpolation_masks)
 DEALLOCATE(extfld,fullfld)
 NULLIFY(interpolation_mask)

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

  CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
                     ifsfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst),&
                     missing_data,.TRUE.,&
                     fmin,fmean,fmax,fstd,nmiss)

   WRITE(6,*)'After repl. SST with Ts over ice'
   WRITE(6,'(3(A9,1X,f8.4))')' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax
 ENDIF

 allfld(:,:,1:2) = ifsfld(:,:,1:2)

 DEALLOCATE(valid_points)
 DEALLOCATE(valid_points_host,vph_copy)
 DEALLOCATE(rdum,rdum2)
 DEALLOCATE(ifsfld)

 RETURN

END SUBROUTINE merge_ifs
