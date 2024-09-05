SUBROUTINE merge_racmo(infile,nreadkey,intpgeo,outgeo,allfld,seamap)
 
 !
 ! Interpolation of RACMO SST/SIC
 !
 ! Bert van Ulft, KNMI 2018, based on merge_ifs by Ulf Andrae
 !

 ! Modules

 USE glkind,             ONLY  : jpim,jprb
 USE typez,              ONLY  : geometry,grib_api_key
 USE grib_api,           ONLY  : grib_close_file
 USE grib_api_list,      ONLY  : glist,lgribprint,lgribinfo,soft_check_key, &
                                 init_grib_api_key,print_grib_api_key
 USE interpol,           ONLY  : setup_interpol,setup_weights,interpolate, &
                                 int_print,missing_data
 USE namelist_control,   ONLY  : order,printlev,adjust_sst_under_ice

 IMPLICIT NONE

 INTEGER, PARAMETER           :: nrcmkey=4

 ! Input
 CHARACTER(LEN=*),   INTENT(IN)    :: infile
 INTEGER(KIND=jpim), INTENT(IN)    :: nreadkey
 TYPE (geometry),    INTENT(IN)    :: intpgeo,outgeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 LOGICAL,            INTENT(IN)    :: seamap(intpgeo%nlon,intpgeo%nlat)

 ! Local

 INTEGER(KIND=jpim)           :: j,jj,iret,               &
                                 ksst,kice,kts,klsm,      &
                                 mr,gid,nmiss,            &
                                 fillpoint(2)

 REAL(KIND=jprb)              :: fmin,fmax,fmean,fstd

 REAL(KIND=jprb), ALLOCATABLE :: fullfld(:,:,:),rdum(:,:),rcmfld(:,:,:)

 LOGICAL, ALLOCATABLE         :: ltmp(:,:),mask1(:,:),mask2(:,:)

 CHARACTER(len=3)             :: rcmsname(nrcmkey)

 TYPE (grib_api_key)          :: rcmkey(nrcmkey)
 TYPE (geometry)              :: ingeo

 ! ----------------------------------------------------------------


 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 gid = -1

 WRITE(6,*)
 WRITE(6,*)'This is the RACMO SST converter'
 WRITE(6,*)'Open: ',TRIM(infile)

 CALL gropen(gid,infile)

 ! Copy geometric information
 ingeo = glist(gid)%geo

 !
 ! Allocate and initialize fields
 !

 ALLOCATE(fullfld(ingeo%nlon,ingeo%nlat,nrcmkey),    &
           rcmfld(outgeo%nlon,outgeo%nlat,nrcmkey))

  rcmfld = 0._jprb
 fullfld = 0._jprb

 !
 ! Read RACMO SST, SIC, cannot use shortname, use pid instead
 !
 WRITE(6,*)
 WRITE(6,*)'Read fields from file:'
 CALL init_grib_api_key(nrcmkey,rcmkey)
 
 kice=1
 ksst=2
  kts=3
 klsm=4
 rcmsname(kice) = "ci"
 rcmsname(ksst) = "sst"
 rcmsname( kts) = "ts"
 rcmsname(klsm) = "lsm"

 rcmkey(1:4)%shortname = '#'
 rcmkey(1:4)%pid       = (/91,11,11,81/)
 rcmkey(1:4)%levtype   = (/'meanSea          ',&
                           'meanSea          ',&
                           'heightAboveGround',&
                           'heightAboveGround' /)
 rcmkey(1:4)%level     = 0
 rcmkey(1:4)%nnn       = 0
 rcmkey(1:4)%tri       = 0

 DO j = 1,nrcmkey

    ! Read from file, all fields always expected to be present
    WRITE(6,*)'  ', TRIM(rcmsname(j))

    CALL soft_check_key(rcmkey(j),glist(gid)%key,glist(gid)%nkey)
    CALL gread(gid,ingeo%nlon,ingeo%nlat,rcmkey(j),  &
               fullfld(1:ingeo%nlon,1:ingeo%nlat,j))

    IF ( rcmkey(j)%pos == -1 .OR. rcmkey(j)%pos == -99 ) THEN
       CALL print_grib_api_key('Could not find:',rcmkey(j))
       CALL abort
    ENDIF
    WRITE(6,*)'    done'

 ENDDO

 CALL grib_close_file(glist(gid)%unit,iret)

 !
 ! Setup interpolation
 !
 WRITE(6,*)
 WRITE(6,*)'Prepare for interpolation'

 ! Setup the interpolation weights
 order=1
 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
 CALL setup_interpol(ingeo,intpgeo)
 
 !
 ! Interpolation
 !
 WRITE(6,*)
 WRITE(6,*)'Interpolation'
 DO j=1,nrcmkey

    IF ( j == klsm ) CYCLE

    WRITE(6,*)'  ', TRIM(rcmsname(j))

    IF (j == kts) THEN
       ltmp = .TRUE.
    ELSE
       WRITE(6,*) '    Define interpolation mask from lsm'
       ltmp = (fullfld(1:ingeo%nlon,1:ingeo%nlat,klsm) <= 0.5_jprb)
    ENDIF

    int_print = printlev
    CALL setup_weights(order,intpgeo,ingeo,ltmp)

    fmin  = MINVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    fmax  = MAXVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    fmean =    SUM(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))/  &
                   FLOAT(ingeo%nlon*ingeo%nlat)
    WRITE(6,*)'    stats before and after interpolation'
    WRITE(6,*)'                      min        mean         max'
    WRITE(6,'(a,3f12.5)')'       before ',fmin,fmean,fmax

    rcmfld(:,:,j) = missing_data 
    CALL interpolate(order,                      &
                  ingeo%nlon, ingeo%nlat,fullfld(:,:,j), &
                  intpgeo%nlon,intpgeo%nlat,             &
                  rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

    fmin  = MINVAL(rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    fmax  = MAXVAL(rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    fmean =    SUM(rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,j))/  &
                   FLOAT(intpgeo%nlon*intpgeo%nlat)
    WRITE(6,'(a,3f12.5)')'        after ',fmin,fmean,fmax

 ENDDO

 DEALLOCATE(ltmp,fullfld)

 !
 ! Replace SST values < 272.16 with surface temperature 
 ! This is to have more realistic temperatures over ice 
 !
 WRITE(6,*)
 WRITE(6,*)'Adjusting SST under ice'
 IF ( adjust_sst_under_ice ) THEN
    WHERE( ABS(rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst)-missing_data) > 1._jprb .AND. &
               rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst) < 272.16_jprb )
               rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst) = &
               rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,kts ) 
    END WHERE
    WRITE(6,*)'  done'
 ELSE
    WRITE(6,*)'  skipped'
 ENDIF

 CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
                    rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst),&
                    missing_data,.TRUE.,&
                    fmin,fmean,fmax,fstd,nmiss)
 WRITE(6,*)'  stats after repl. with Ts over ice, ksst =', ksst
 WRITE(6,*)'                      min        mean         max'
 WRITE(6,'(a,3f12.5)')'              ',fmin,fmean,fmax

 !
 ! Fill SST field along coast
 !
 mr = -1
 WRITE(6,*)
 WRITE(6,*)'Call fill_missing to fill data gaps, mr<0 ==> fill all gaps'
 WRITE(6,*)'Max radius to search for valid data points: mr =', mr

 fillpoint = (/kice,ksst/)
 ALLOCATE(rdum(intpgeo%nlon,intpgeo%nlat), &
         mask1(intpgeo%nlon,intpgeo%nlat), &
         mask2(intpgeo%nlon,intpgeo%nlat))

 DO j=1,2

    jj = fillpoint(j)
    WRITE(6,*)'  ',rcmsname(j)

    ! Mask 1 tells you where you have your missing data
    ! Mask 2 tells which data you can use when searching

    mask1 = .TRUE.
    mask2 = .FALSE.
    WHERE( ABS(rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,jj)-missing_data) < 1._jprb .AND. seamap )
       mask1 = .FALSE.
    ENDWHERE
    WHERE( ABS(rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,jj)-missing_data) > 1._jprb )
       mask2 = .TRUE.
    ENDWHERE

    CALL fill_missing(intpgeo%nlon,intpgeo%nlat,mr,                           &
                      mask1,mask2,rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,jj),   &
                      rdum,.FALSE.,1.0_jprb,.TRUE.,1)

    WHERE( .NOT. seamap ) 
       rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,jj) = missing_data
    ENDWHERE

    CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
                       rcmfld(1:intpgeo%nlon,1:intpgeo%nlat,jj),&
                       missing_data,.TRUE.,&
                       fmin,fmean,fmax,fstd,nmiss)

    WRITE(6,*)'  stats after filling missing data'
    WRITE(6,*)'                      min        mean         max'
    WRITE(6,'(a,3f12.5)')'              ',fmin,fmean,fmax

 ENDDO

 allfld(:,:,1:2) = rcmfld(:,:,1:2)

 DEALLOCATE(mask1,mask2)
 DEALLOCATE(rdum,rcmfld)

 RETURN

END SUBROUTINE merge_racmo
