SUBROUTINE ec2ald_sst(infile,outfile)
 
 !
 ! Interpolation of SST and SIC with land-sea mask
 !
 ! Based on ec2ald by Ulf Andrae, 2005, SMHI
 ! Mariken Homleid, 2008, met.no
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,     ONLY : geometry,gribkey
 USE griblist,  ONLY : glist,lgribprint,lgribinfo,                      &
                       soft_check_key,print_geo,print_gribkey
 USE spectral , ONLY : lnoextz
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate,        &
                       int_print,missing_data
 USE namelist_control, ONLY : outgeo,readkey,order,climate_file,        &
                              printlev,outkey
 USE cadre,     ONLY : use_saved_cadre

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile
 LOGICAL :: lsmask = .TRUE.

 ! Local

 INTEGER(KIND=jpim) :: j,iret,       &
            lunit,faunit,            &
            nreadkey,                &
            knrec,                   &
            ksst,kice,kts,           &
            mr

 REAL(KIND=jprb)   :: wx,wy
 REAL(KIND=jprb)   :: FMIN, FMAX, FMEAN

 REAL(KIND=jprb),    ALLOCATABLE ::  allfld(:,:,:),                         &
                         fullfld(:,:,:),rdum(:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:), mask1(:,:)

 LOGICAL :: lwrap = .FALSE.

 TYPE (gribkey)  :: surfkey,climkey
 TYPE (geometry) :: ingeo,climgeo,filegeo,intpgeo

 ! ----------------------------------------------------------------

 ! Open and close the climate file to get the output geometry
 faunit = 23
 use_saved_cadre = .TRUE.
 CALL openfa(faunit,climate_file,climgeo,climkey,knrec)
 climgeo%nlev = -1
 IF (printlev > 0 ) THEN
    WRITE(6,*)'Climate geometry:'
    CALL print_geo(climgeo)
 ENDIF
 IF(climgeo%nlon_e > 0 .OR. climgeo%nlat_e > 0) THEN
   LNOEXTZ = .FALSE.
 ELSE
   LNOEXTZ = .TRUE.
 ENDIF

 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.

 CALL gropen(lunit,infile)

 ! Copy geometric information
 ingeo   = glist%geo
 filegeo = glist%geo

 IF ( ingeo%projection == 0 ) THEN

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
       ! Make sure ingeo%west < ingeo%east
       !

       IF ( ingeo%west > ingeo%east ) THEN
          ingeo%west = ingeo%west - 360._jprb
          ingeo%east = ingeo%east - 360._jprb
       ENDIF

       !
       ! Add one column at each end 
       !

       lwrap      = .TRUE.
       ingeo%nlon = ingeo%nlon + 2
       ingeo%east = ingeo%east + ingeo%dlon
       ingeo%west = ingeo%west - ingeo%dlon

       WRITE(6,*)'New geometry'
       CALL print_geo(ingeo)
       WRITE(6,*)

    ENDIF

 ENDIF
 
 !
 ! Setup output geometry and namelist
 !

 CALL setup_ecmwf_sst(nreadkey,climgeo)

 IF (printlev > 0 ) THEN

    WRITE(6,*)'Input geometry:'
    CALL print_geo(ingeo)

    WRITE(6,*)'Output geometry:'
    CALL print_geo(outgeo)

 ENDIF

 !
 ! Allocate and initialize fields
 !
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey), &
          fullfld(ingeo%nlon, ingeo%nlat,nreadkey))

  allfld = 0._jprb
 fullfld = 0._jprb


 !
 ! Read ECMWF SST, SIC
 !

 WRITE(6,*)'Read ECMWF SST, SIC and Ts '

 DO j=1,nreadkey

    IF (printlev > 1 ) CALL print_gribkey('Try:',readkey(j))
    CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),  &
               fullfld(1:filegeo%nlon,1:filegeo%nlat,j))

    IF ( readkey(j)%pos == -1 .OR. readkey(j)%pos == -99 ) THEN
       CALL print_gribkey('Could not find:',readkey(j))
       CALL abort
    ENDIF

    IF ( lwrap ) THEN
        fullfld(2:filegeo%nlon+1,:,j) = fullfld(1:filegeo%nlon  ,:,j)
        fullfld(1               ,:,j) = fullfld(  filegeo%nlon+1,:,j)
        fullfld(ingeo%nlon      ,:,j) = fullfld(2               ,:,j)
    ENDIF

 ENDDO

 CALL pbclose(lunit,iret)

! Find SST key
 surfkey%ppp = 034
 surfkey%lll = 000
 surfkey%ttt = 001
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 ksst = surfkey%pos
! SIC
 surfkey%ppp = 031
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 kice = surfkey%pos
! Ts
 surfkey%ppp = 235
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 kts = surfkey%pos

 !
 ! Setup interpolation
 !

 IF (printlev > 1 ) THEN
    WRITE(6,*)
    WRITE(6,*)'Prepare for interpolation'
    WRITE(6,*)
 ENDIF

 !
 ! Do not interpolate the extention zone
 !
 intpgeo = outgeo
 IF(LNOEXTZ) THEN
   intpgeo%nlon = outgeo%nlon
   intpgeo%nlat = outgeo%nlat
 ELSE
   intpgeo%nlon = outgeo%nlon - outgeo%nlon_e
   intpgeo%nlat = outgeo%nlat - outgeo%nlat_e
 ENDIF

 ! Setup the interpolation weights
 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
 CALL setup_interpol(ingeo,intpgeo)


 DO j=1,nreadkey

    IF (lsmask .AND. j.ne.kts) THEN
       WRITE(6,*) 'Define interpolation mask ltmp from sst>271. '
       ltmp = (fullfld(1:ingeo%nlon,1:ingeo%nlat,ksst) > 271._jprb ) 
    ELSE
       ltmp = .TRUE.
    ENDIF

    int_print = printlev
    CALL setup_weights(order,intpgeo,ingeo,ltmp)

    FMIN = MINVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMAX = MAXVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMEAN = SUM(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))/  &
          FLOAT(ingeo%nlon*ingeo%nlat)
    WRITE(6,*)'Before interpolate, j =', j 
    WRITE(6,*)'       FMIN  =', FMIN 
    WRITE(6,*)'       FMAX  =', FMAX 
    WRITE(6,*)'       FMEAN =', FMEAN 

    IF (printlev > 1 ) CALL print_gribkey('Interpolate:',readkey(j))
    allfld(:,:,j) = missing_data 
    CALL interpolate(order,                      &
                  ingeo%nlon, ingeo%nlat,fullfld(:,:,j), &
                  intpgeo%nlon,intpgeo%nlat,allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

    FMIN = MINVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    FMAX = MAXVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    FMEAN = SUM(allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))/  &
          FLOAT(intpgeo%nlon*intpgeo%nlat)
    WRITE(6,*)'After interpolate, j =', j 
    WRITE(6,*)'       FMIN  =', FMIN 
    WRITE(6,*)'       FMAX  =', FMAX 
    WRITE(6,*)'       FMEAN =', FMEAN 

 ENDDO

 DEALLOCATE(ltmp,fullfld)

 ! v1: Replace SST values over sea ice with 271. (~ -2.16 deg. C)
 ! v2: Replace SST values over sea ice with surface temperature
 ! v3: Replace SST values < -1 with surface temperature
 ! v5: Replace SST values < 272.16 with surface temperature
 WHERE( ABS(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst)-missing_data)>1. .and. &
            allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst) < 272.16_jprb)
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst) = allfld(1:intpgeo%nlon,1:intpgeo%nlat,kts) 
 END WHERE

 FMIN = MINVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst))
 FMAX = MAXVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst))
 FMEAN = SUM(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst))/  &
                    FLOAT(intpgeo%nlon*intpgeo%nlat)
 WRITE(6,*)'After repl. with 271. over ice, ksst =', ksst
 WRITE(6,*)'After repl. with Ts over ice, ksst =', ksst
 WRITE(6,*)'       FMIN  =', FMIN
 WRITE(6,*)'       FMAX  =', FMAX
 WRITE(6,*)'       FMEAN =', FMEAN

 ! Fill SST field along coast
 WRITE(6,*) 'Call fill_missing to fill data gaps'
 mr = 40 
 WRITE(6,*) 'Max radius to search for valid data points: mr =', mr        
 ! Mask 1 tells you where you have your missing data
 ! Mask 2 tells which data you can use when searching
 ALLOCATE(mask1(intpgeo%nlon,intpgeo%nlat))
 mask1 = ( ABS(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst)-missing_data)>1. )
 ALLOCATE(rdum(intpgeo%nlon,intpgeo%nlat))

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,mr,                             &
                   mask1,mask1,allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst),   &
                   rdum,.FALSE.,1.0_jprb,.FALSE.,0)

 DEALLOCATE(mask1)
 DEALLOCATE(rdum)

 FMIN = MINVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst))
 FMAX = MAXVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst))
 FMEAN = SUM(allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst))/  &
                    FLOAT(intpgeo%nlon*intpgeo%nlat)
 WRITE(6,*)'After fill_missing, ksst =', ksst
 WRITE(6,*)'       FMIN  =', FMIN 
 WRITE(6,*)'       FMAX  =', FMAX 
 WRITE(6,*)'       FMEAN =', FMEAN 

 ! 
 ! Biperiodize the interpolated gridpoint data (because it is not done in output_2_fa ) ?
 ! BAD IDEA HERE: better set to missing!

 DO j=1,nreadkey 

    IF (readkey(j)%nnn == 1) CYCLE
    allfld( (outgeo%nlon-outgeo%nlon_e+1):outgeo%nlon,:, j) = missing_data
    allfld( :, (outgeo%nlat-outgeo%nlat_e+1):outgeo%nlat, j) = missing_data

    IF (printlev > 1 ) CALL print_gribkey('Fill extension zone:',readkey(j))

 ENDDO

 !        
 ! Output
 !

 IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.ald'

 IF (ASSOCIATED(glist%ahalf)) DEALLOCATE(glist%ahalf,glist%bhalf)
 IF (ASSOCIATED(glist%afull)) DEALLOCATE(glist%afull,glist%bfull)

 ALLOCATE(glist%ahalf(outgeo%nlev+1),glist%bhalf(outgeo%nlev+1))
 glist%ahalf = (/0.0_jprb,0.0_jprb/)
 glist%bhalf = (/0.5_jprb,1.0_jprb/)

 CALL  output_2_fa(outkey,        &
                   nreadkey,      &
                   outfile,       &
                   allfld(:,:,1:nreadkey))


 DEALLOCATE(allfld)

 RETURN

END SUBROUTINE ec2ald_sst
