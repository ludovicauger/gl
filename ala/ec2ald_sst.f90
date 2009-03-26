SUBROUTINE ec2ald_sst(infile,outfile)
 
 !
 ! Interpolation of SST and SIC with land-sea mask
 !
 ! Based on ec2ald by Ulf Andrae, 2005, SMHI
 ! Mariken Homleid, 2008, met.no
 !

 ! Modules

 USE types,     ONLY : geometry,gribkey,levels
 USE griblist,  ONLY : glist,lgribprint,lgribinfo,maxkey,               &
                       soft_check_key,check_geo,print_geo,print_gribkey,&
                       lmakemean
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate
 USE rotations, ONLY : rotate_winds
 USE namelist_control, ONLY : outgeo,readkey,order,climate_file,        &
                              ahalf,bhalf,afull,bfull,printlev,         &
                              max_atmkey,atmkey
 USE constants, ONLY : gconv,rd1
 USE cadre,     ONLY : use_saved_cadre

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile
 LOGICAL :: lsmask = .TRUE.

 ! Local

 INTEGER :: i,ii,j,jj,iret,                &
            lunit,ounit,faunit,            &
            nreadkey,    		   &
            lev,knrec,ntyp,   		   &
            nreadkey_input,                &
            npar_surf,                     &
            npar_surf_clim,                &
            npar_mlev,                     &
            klsm,kst,ksst,kice,            &
            mr

 REAL   :: wx,wy
 REAL   :: FMIN, FMAX, FMEAN

 REAL,    ALLOCATABLE ::  allfld(:,:,:),                         &
                         fullfld(:,:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:), mask1(:,:)

 LOGICAL ::                lwrap = .FALSE.

 TYPE (gribkey)  :: inkey,surfkey,climkey
 TYPE (geometry) :: ingeo,climgeo
 TYPE (levels)   :: inlev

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

 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.

 CALL gropen(lunit,infile)

 ! Copy geometric information
 ingeo   = glist%geo

 IF ( ingeo%projection == 0 ) THEN

    !
    ! Check if this is an wrap around field
    !
    ! make it between [-180,180]

    wx = ingeo%west - ingeo%dlon
    IF ( wx >  180. ) wx = wx - 360.
    IF ( wx < -180. ) wx = wx + 360.
    wy = ingeo%east
    IF ( wy >  180. ) wy = wy - 360.
    IF ( wy < -180. ) wy = wy + 360.

    IF ( ABS(wx-wy) < 1.e-3 ) THEN

       !
       ! Make sure ingeo%west < ingeo%east
       !

       IF ( ingeo%west > ingeo%east ) THEN
          ingeo%west = ingeo%west - 360.
          ingeo%east = ingeo%east - 360.
       ENDIF

       !
       ! Add one column at each end 
       !

       WRITE(6,*)'This is a wrap around field'
       WRITE(6,*)'Old geometry'
       CALL print_geo(ingeo)

       lwrap      = .TRUE.
       ingeo%nlon = ingeo%nlon+2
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

 ! Force number of levels to one
 outgeo%nlev = 1

 IF (printlev > 0 ) THEN

    WRITE(6,*)'Input geometry:'
    CALL print_geo(ingeo)

    WRITE(6,*)'Output geometry:'
    CALL print_geo(outgeo)

 ENDIF

 !
 ! Allocate and initialize fields
 !
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey),		&
          fullfld(ingeo%nlon, ingeo%nlat,nreadkey))

  allfld = 0.
 fullfld = 0.


 !
 ! Read ECMWF SST, SIC
 !

 WRITE(6,*)'Read ECMWF SST and SIC '

 DO j=1,nreadkey

    IF (printlev > 1 ) CALL print_gribkey('Try:',readkey(j))
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,readkey(j),fullfld(1:ingeo%nlon,1:ingeo%nlat,j))

    IF ( lwrap ) THEN
        fullfld(2:ingeo%nlon+1,:,j) = fullfld(1:ingeo%nlon  ,:,j)
        fullfld(1               ,:,j) = fullfld(  ingeo%nlon+1,:,j)
        fullfld(ingeo%nlon      ,:,j) = fullfld(2               ,:,j)
    ENDIF

 ENDDO

 CALL pbclose(lunit,iret)

 !
 ! Setup interpolation
 !

 IF (printlev > 1 ) THEN
    WRITE(6,*)
    WRITE(6,*)'Prepare for interpolation'
    WRITE(6,*)
 ENDIF

 ! Setup the interpolation weights
 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))

 IF (lsmask) THEN
    WRITE(6,*) 'Define interpolation mask ltmp from sst>260.'
    ltmp = (fullfld(1:ingeo%nlon,1:ingeo%nlat,2) > 260. ) 
 ELSE
    ltmp = .TRUE.
 ENDIF

 CALL setup_interpol(ingeo,outgeo)
 CALL setup_weights(order,outgeo,ingeo,ltmp)

 DO j=1,nreadkey

    FMIN = MINVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMAX = MAXVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMEAN = SUM(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))/  &
          FLOAT(ingeo%nlon*ingeo%nlat)
    WRITE(6,*)'Before interpolate, j =', j 
    WRITE(6,*)'       FMIN  =', FMIN 
    WRITE(6,*)'       FMAX  =', FMAX 
    WRITE(6,*)'       FMEAN =', FMEAN 

    IF (printlev > 1 ) CALL print_gribkey('Interpolate:',readkey(j))
    CALL interpolate(order,                      &
                  ingeo%nlon, ingeo%nlat,fullfld(:,:,j), &
                  outgeo%nlon,outgeo%nlat, allfld(:,:,j))

    FMIN = MINVAL(allfld(1:outgeo%nlon,1:outgeo%nlat,j))
    FMAX = MAXVAL(allfld(1:outgeo%nlon,1:outgeo%nlat,j))
    FMEAN = SUM(allfld(1:outgeo%nlon,1:outgeo%nlat,j))/  &
          FLOAT(outgeo%nlon*outgeo%nlat)
    WRITE(6,*)'After interpolate, j =', j 
    WRITE(6,*)'       FMIN  =', FMIN 
    WRITE(6,*)'       FMAX  =', FMAX 
    WRITE(6,*)'       FMEAN =', FMEAN 

 ENDDO

 DEALLOCATE(ltmp)
 DEALLOCATE(fullfld)


 ! Save SST key
 surfkey%ppp = 034
 surfkey%lll = 000
 surfkey%ttt = 001
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 ksst = surfkey%pos

 ! Fill SST field along coast
 WRITE(6,*) 'Call fill_missing to fill data gaps'
 mr = 7 
 WRITE(6,*) 'Max radius to search for valid data points: mr =', mr        
 ! Mask 1 tells you where you have your missing data
 ! Mask 2 tells which data you can use when searching
 ALLOCATE(mask1(outgeo%nlon,outgeo%nlat))
 mask1 = (allfld(1:outgeo%nlon,1:outgeo%nlat,ksst) > -998. ) 
 CALL fill_missing(outgeo%nlon,outgeo%nlat,mr,                             &
                   mask1,mask1,allfld(1:outgeo%nlon,1:outgeo%nlat,ksst),   &
                   .FALSE.)

 FMIN = MINVAL(allfld(1:outgeo%nlon,1:outgeo%nlat,ksst))
 FMAX = MAXVAL(allfld(1:outgeo%nlon,1:outgeo%nlat,ksst))
 FMEAN = SUM(allfld(1:outgeo%nlon,1:outgeo%nlat,ksst))/  &
                    FLOAT(outgeo%nlon*outgeo%nlat)
 WRITE(6,*)'After fill_missing, ksst =', ksst
 WRITE(6,*)'       FMIN  =', FMIN 
 WRITE(6,*)'       FMAX  =', FMAX 
 WRITE(6,*)'       FMEAN =', FMEAN 
 DEALLOCATE(mask1)

 ! Replace SST values over sea ice with missing = -999.0
 ! Find  ICE key
 surfkey%ppp = 031
 surfkey%lll = 000
 surfkey%ttt = 001
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 kice = surfkey%pos

 IF (kice > 0 ) THEN
   WHERE(allfld(:,:,kice) > 0.5)
     allfld(:,:,ksst) = -999.0
   END WHERE
 ENDIF

 FMIN = MINVAL(allfld(1:outgeo%nlon,1:outgeo%nlat,ksst))
 FMAX = MAXVAL(allfld(1:outgeo%nlon,1:outgeo%nlat,ksst))
 FMEAN = SUM(allfld(1:outgeo%nlon,1:outgeo%nlat,ksst))/  &
                    FLOAT(outgeo%nlon*outgeo%nlat)
 WRITE(6,*)'After repl. with misssing (-999.0) over ice, ksst =', ksst
 WRITE(6,*)'       FMIN  =', FMIN 
 WRITE(6,*)'       FMAX  =', FMAX 
 WRITE(6,*)'       FMEAN =', FMEAN 
 ! 
 ! Biperiodize the interpolated gridpoint data (because it is not done in output_2_fa )
 ! Do not touch the climate data since they are already biperiodic
 !

 DO j=1,nreadkey 
    IF (readkey(j)%nnn == 1) CYCLE
    CALL biper(allfld(:,:,j),outgeo%nlon,outgeo%nlat,outgeo%nlon_e,outgeo%nlat_e)
    IF (printlev > 1 ) CALL print_gribkey('Biper:',readkey(j))
 ENDDO

 !        
 ! Output
 !

 IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.ald'

 IF (ASSOCIATED(glist%ahalf)) DEALLOCATE(glist%ahalf,glist%bhalf)
 IF (ASSOCIATED(glist%afull)) DEALLOCATE(glist%afull,glist%bfull)

 ALLOCATE(glist%ahalf(outgeo%nlev+1),glist%bhalf(outgeo%nlev+1))

 glist%ahalf = ahalf(1:outgeo%nlev+1)
 glist%bhalf = bhalf(1:outgeo%nlev+1)

 CALL  output_2_fa(nreadkey,      &
                   outfile,       &
                   allfld(:,:,1:nreadkey))

 RETURN

 ! DEALLOCATE(allfld,ltmp)

END SUBROUTINE ec2ald_sst
