PROGRAM domain_prop
 
 !
 ! Extract selected domain properties 
 ! 
 ! Usage :
 !
 ! domain_prop GRIB/FA/lfi [-f/-l] [-FLAG]
 !
 ! Where availabled FLAGs are defined in the 
 ! cases below
 ! 
 ! glkind, only: jpim,jprb
 ! Use -f for FA files and -l for lfi files
 ! 
 ! Ulf Andrae, SMHI, 2009-2019
 !

 USE glkind,           ONLY : jpim,jprb,jprd
 USE typez,            ONLY : geometry,grib_api_key
 USE fa_and_grib,      ONLY : trans_printlev, init_trans
 USE grib_api_list,    ONLY : glist,lgribprint,nhead
 USE namelist_control, ONLY : ahalf,bhalf,input_format,naminterp, &
                              outgeo,outkey,printlev,qgropen,rvalue, &
                              init_naminterp
 USE interpol,         ONLY : lat,lon, clear_interpol,setup_interpol, &
                              setup_weights,inside,demand_inside
 USE konstants,        ONLY : gravit,refpres,rho,radi
 USE rotations,        ONLY : regrot
#ifdef ALADIN
 USE cadre,            ONLY : do_clear_cadre,zcad4, clear_cadre
 USE hacks,            ONLY : c_drhook_not_mpi
#endif

 IMPLICIT NONE

 ! External
 INTEGER(KIND=jpim) :: iargc

 ! Local
 
 INTEGER, PARAMETER :: nunit = 9

 INTEGER(KIND=jpim) :: numarg,ierr,     &
            iminlat,iminlon,      &
            imaxlat,imaxlon,      &
            i,j,fid

 REAL(KIND=jprb) :: hgt_low_mlev,resol

 LOGICAL :: found_namelist,geo_diff,rot_diff,spec_diff, &
            too_small,done_final
 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 CHARACTER(LEN=200) :: file = ' ',flag = ' ',config = ' ', & 
                       value = ' '
 CHARACTER(LEN=20) :: field

 REAL(KIND=jprb), ALLOCATABLE :: fld(:,:)

 TYPE(grib_api_key) :: key

 TYPE(geometry) :: geo,rotgeo

 !------------------------------------------------------------
#ifdef ALADIN
 
 ! Make sure Dr Hook does not call MPI init
 CALL C_DRHOOK_NOT_MPI()
#endif

 ! Init 

 lgribprint     = .FALSE.
 found_namelist = .FALSE.
 input_format   = 'GRIB'
 config         = ' '
 file           = '#'
 fid            = -1

 ! Setup translations and turn off warnings and diagnostics
 
 CALL init_naminterp
 CALL init_trans
 trans_printlev = 0
 printlev       = 0

 ! Get the number of arguments
 numarg = iargc()

 IF ( numarg == 0 ) THEN
    WRITE(6,*)'Please give a filename and some flags'
    CALL abort
 ENDIF

 ! Set read_flags

 i = 1
 ARG_LOOP : DO WHILE ( i <= numarg )

    CALL getarg(i,flag)
    i=i+1

    SELECT CASE(TRIM(flag))
#ifdef ALADIN
       CASE('-4JB','-DOMAIN_CHECK')
         config = TRIM(flag(2:))
         do_clear_cadre = .FALSE.
#endif
       CASE('-MAX_EXTR')
        config = TRIM(flag(2:))
        SUB_LOOP : DO WHILE ( i <= numarg )
         CALL getarg(i,flag)
         i=i+1
         CALL getarg(i,value)
         i=i+1
         READ(value,*)rvalue
         SELECT CASE(TRIM(flag))
          CASE('-NLON')
           geo%nlon = NINT(rvalue)
          CASE('-NLAT')
           geo%nlat = NINT(rvalue)
          CASE('-LATC')
           geo%latc = rvalue
          CASE('-LONC')
           geo%lonc = rvalue
          CASE('-LAT0')
           geo%projlat = rvalue
           geo%projlat2 = rvalue
          CASE('-LON0')
           geo%projlon = rvalue
          CASE('-GSIZE')
           geo%dlat = rvalue
           geo%dlon = rvalue
         END SELECT
        ENDDO SUB_LOOP

        IF (ABS(geo%projlat) == 0.0_jprb ) THEN
          geo%gridtype = 'mercator'
        ELSEIF (ABS(geo%projlat) == 90.0_jprb ) THEN
          geo%gridtype = 'polar_stereographic'
        ELSE
          geo%gridtype = 'lambert'
        ENDIF

        CALL check_geo(geo)
         
       CASE('-MAX_EXT','-LOW_LEFT',            &
            '-DTG','-MARS_DOMAIN',             &
            '-DATE','-LATLON','-LATLON2',      &
            '-QCHECK','-EKF_OFFLINE')
         config = TRIM(flag(2:))
       CASE('-NLEV')
         qgropen = .TRUE.
         config = TRIM(flag(2:))
       CASE('-CHECK_FIELD')
         config = TRIM(flag(2:))
         CALL getarg(i,field)
          i = i+1
       CASE('-d')
         CALL getarg(i,flag)
         READ(flag,'(F4.1)')resol
          i = i+1
       CASE('-f')
          input_format = 'FA'
       CASE('-l')
          input_format = 'LFI'
       CASE('-n')
          found_namelist = .TRUE.
   
          CALL getarg(i,flag)
          i = i+1
          OPEN(nunit,FILE=TRIM(flag),STATUS='OLD')
          READ(nunit,naminterp,IOSTAT=ierr)
          IF (ierr /= 0 ) THEN
             WRITE(6,*)'Could not open or read naminterp'
             WRITE(6,naminterp)
             CALL abort
          ENDIF
   
          IF ( printlev > 0 ) THEN
             WRITE(6,*)
             WRITE(6,*)'Using namelist :',TRIM(flag)
             WRITE(6,*)
          ENDIF

       CASE DEFAULT
          IF ( flag(1:1) == '-' ) THEN
             WRITE(6,*)'Unknown flag:',TRIM(flag)
          ELSE
             file = TRIM(flag)
          ENDIF
    END SELECT

 ENDDO ARG_LOOP

 ! Open GRIB/FA/lfi file
 IF ( TRIM(file) /= '#' ) CALL aopen(fid,file)

 SELECT CASE(TRIM(config))
 
 CASE('CHECK_FIELD')

    j = 0 
    DO i=1,glist(fid)%nkey
      IF ( TRIM(glist(fid)%key(i)%faname) == TRIM(field) ) THEN
         j = 1
         EXIT
      ENDIF
    ENDDO
    WRITE(6,*) j

 CASE('QCHECK')

    DO i=1,glist(fid)%nkey
      IF ( TRIM(glist(fid)%key(i)%faname) == 'S001HUMI.SPECIFI' ) THEN
         WRITE(6,*) glist(fid)%key(i)%nnn
         EXIT
      ENDIF
    ENDDO
    
 CASE('MAX_EXT','MAX_EXTR')

    ! Setup interpolation to get lat/lon field
    IF ( TRIM(file) /= '#' ) geo = glist(fid)%geo
    CALL setup_interpol(geo,geo)

    iminlat = FLOOR(MINVAL(lat))   - 1
    iminlon = FLOOR(MINVAL(lon))   - 1
    imaxlat = CEILING(MAXVAL(lat)) + 1
    imaxlon = CEILING(MAXVAL(lon)) + 1

    iminlat = MAX(iminlat, -90)
    iminlon = MAX(iminlon,-180)
    imaxlat = MIN(imaxlat,  90)
    imaxlon = MIN(imaxlon, 180)

    WRITE(6,'(I4.3)')iminlat
    WRITE(6,'(I4.3)')iminlon
    WRITE(6,'(I4.3)')imaxlat
    WRITE(6,'(I4.3)')imaxlon

    CALL clear_interpol
 
 CASE('MARS_DOMAIN')

    ! Setup interpolation to get lat/lon field
    IF ( TRIM(file) /= '#' ) geo = glist(fid)%geo

    SELECT CASE(TRIM(geo%gridtype))
     CASE('lambert')

      rotgeo%gridtype='rotated_ll'
      rotgeo%polon=geo%projlon
      rotgeo%polat=geo%projlat-90.0_jprb
      rotgeo%dlon = resol
      rotgeo%dlat = resol

      too_small  = .TRUE.
      done_final = .FALSE.
      i=0
      DO WHILE ( too_small .AND. i < 25 ) 

        CALL regrot(geo%west,geo%south,   &
                rotgeo%west,rotgeo%south, &
                rotgeo%polon,rotgeo%polat,1)

        CALL regrot(geo%east,geo%north,   &
                rotgeo%east,rotgeo%north, &
                rotgeo%polon,rotgeo%polat,1)

        rotgeo%west  = rotgeo%west  - i*resol
        rotgeo%south = rotgeo%south - i*resol
        rotgeo%east  = rotgeo%east  + i*resol
        rotgeo%north = rotgeo%north + i*resol

        ! Make sure we have enough points outside 
        ! for the interpolation

        rotgeo%nlon = NINT((rotgeo%east  - rotgeo%west  ) / resol ) + 1 
        rotgeo%nlat = NINT((rotgeo%north - rotgeo%south ) / resol ) + 1 

        rotgeo%east  = rotgeo%west  + resol * (rotgeo%nlon-1) 
        rotgeo%north = rotgeo%south + resol * (rotgeo%nlat-1) 

        ALLOCATE(ltmp(rotgeo%nlon,rotgeo%nlat)) 
        ltmp = .TRUE.
        demand_inside = .FALSE.
        CALL setup_interpol(rotgeo,geo)
        CALL setup_weights(3,geo,rotgeo,ltmp)

        too_small = ANY(.NOT.inside)

        IF ( done_final ) EXIT
        IF ( .NOT. too_small ) THEN
         done_final = .TRUE.
         too_small  = .TRUE.
        ENDIF

        DEALLOCATE(ltmp)
        CALL clear_interpol

        i=i+1

      ENDDO

      IF ( too_small ) THEN
        WRITE(6,*)'Did not find a suitable area, abort'
        CALL abort
      ENDIF

      WRITE(6,'(A5,4(F5.1,A1),A9,2(F5.1,A1))') &
                'AREA=',rotgeo%north,'/', &
                        rotgeo%west,'/', &
                        rotgeo%south,'/', &
                        rotgeo%east,',', &
            'ROTATION=',rotgeo%polat,'/',&
                        rotgeo%polon,','

     CASE DEFAULT

       CALL setup_interpol(geo,geo)

       iminlat = FLOOR(MINVAL(lat))   - 1
       iminlon = FLOOR(MINVAL(lon))   - 1
       imaxlat = CEILING(MAXVAL(lat)) + 1
       imaxlon = CEILING(MAXVAL(lon)) + 1

       iminlat = MAX(iminlat, -90)
       iminlon = MAX(iminlon,-180)
       imaxlat = MIN(imaxlat,  90)
       imaxlon = MIN(imaxlon, 180)

       WRITE(6,*)'AREA=',iminlat,'/', &
                         iminlon,'/', &
                         imaxlat,'/', &
                         imaxlon,','

       CALL clear_interpol

    END SELECT
    
 CASE('NLEV')

    WRITE(6,'(I3.3)')glist(fid)%geo%nlev

 CASE('LOW_LEFT')

    WRITE(6,*)glist(fid)%geo%west
    WRITE(6,*)glist(fid)%geo%south

 CASE('DATE')

    i=1
    IF ( glist(fid)%key(2)%date/10000 /= 0 ) i=2
    WRITE(6,'(A,I4.4)')'YEAR   ',glist(fid)%key(i)%date/10000
    WRITE(6,'(A,I2.2)')'MONTH  ',MOD(glist(fid)%key(i)%date/100,100)
    WRITE(6,'(A,I2.2)')'DAY    ',MOD(glist(fid)%key(i)%date,100)
    WRITE(6,'(A,I2.2)')'HOUR   ',glist(fid)%key(i)%time/10000
    WRITE(6,'(A,I2.2)')'MINUTE ',MOD(glist(fid)%key(i)%time,10000)/100
    WRITE(6,'(A,I2.2)')'SECOND ',MOD(glist(fid)%key(i)%time,100)
    WRITE(6,'(A,I2.2)')'LL     ',glist(fid)%key(i)%endstep

 CASE('LATLON')

    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(glist(fid)%geo,glist(fid)%geo)

    DO j=1,glist(fid)%geo%nlat
       DO i=1,glist(fid)%geo%nlon
          WRITE(6,*)lat(i,j),lon(i,j)
       ENDDO
    ENDDO

 CASE('LATLON2')

    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(glist(fid)%geo,glist(fid)%geo)

    OPEN(FILE='lat.dat',UNIT=20)

    DO j=1,glist(fid)%geo%nlat
       WRITE(20,*)lat(:,j)
    ENDDO

    CLOSE(20)
    OPEN(FILE='lon.dat',UNIT=20)

    DO j=1,glist(fid)%geo%nlat
       WRITE(20,*)lon(:,j)
    ENDDO

    CLOSE(20)

    CALL clear_interpol

 CASE('EKF_OFFLINE')

    IF (.NOT. found_namelist ) THEN
       WRITE(6,*)'Please provide a namelist with time information'
       CALL abort
    ENDIF

    hgt_low_mlev = (  ( ahalf(outgeo%nlev+1) + bhalf(outgeo%nlev+1) )    &
                    - ( ahalf(outgeo%nlev  ) + bhalf(outgeo%nlev  ) ) ) / &
                   2 * refpres / ( rho * gravit )

    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(glist(fid)%geo,glist(fid)%geo)

    ALLOCATE(fld(glist(fid)%geo%nlon,glist(fid)%geo%nlat))
    key%faname='ZS'
    CALL aread(fid,glist(fid)%geo%nlon,glist(fid)%geo%nlat,key,fld)

    WRITE(6,*)glist(fid)%geo%nlon*glist(fid)%geo%nlat
    WRITE(6,*)2
    WRITE(6,*)3600._jprb
    WRITE(6,*)outkey%date/10000
    WRITE(6,*)MOD(outkey%date,10000)/100
    WRITE(6,*)MOD(outkey%date,100)
    WRITE(6,*)outkey%time/10000
    DO j=1,glist(nhead)%geo%nlat
       DO i=1,glist(nhead)%geo%nlon
          WRITE(6,*)lat(i,j),lon(i,j),fld(i,j),hgt_low_mlev,hgt_low_mlev
       ENDDO
    ENDDO

    CALL clear_interpol

#ifdef ALADIN
 CASE('4JB','DOMAIN_CHECK')

    !
    ! Reextract and print domain information to be 
    ! used in festat
    !

    IF ( input_format /= 'FA' ) THEN
      WRITE(6,*)'Cannot extract this information from this input format:',input_format
      CALL abort
    ENDIF 
     IF ( ABS(zcad4(15)-zcad4(16)) < 1.e-3_jprd .AND.      &
             (zcad4(15) > 0.0_jprd .OR. zcad4(16) > 0.0_jprd )) THEN

        ! Old file format

        glist(nhead)%geo%lonc     = zcad4(02) / radi
        glist(nhead)%geo%latc     = zcad4(03) / radi
        glist(nhead)%geo%west     = zcad4(04) / radi
        glist(nhead)%geo%south    = zcad4(05) / radi
        glist(nhead)%geo%east     = zcad4(06) / radi
        glist(nhead)%geo%north    = zcad4(07) / radi
        glist(nhead)%geo%projlon  = zcad4(08) / radi
        glist(nhead)%geo%projlat  = zcad4(09) / radi
        glist(nhead)%geo%projlat2 = zcad4(09) / radi
        glist(nhead)%geo%dlat     = zcad4(15)
        glist(nhead)%geo%dlon     = zcad4(16)

      ELSEIF ( ABS(zcad4(07)-zcad4(08)) < 1.e-2_jprd) THEN

        ! New file format

        glist(nhead)%geo%projlon  = zcad4(03) / radi
        glist(nhead)%geo%projlat  = zcad4(04) / radi
        glist(nhead)%geo%projlat2 = zcad4(04) / radi
        glist(nhead)%geo%lonc     = zcad4(05) / radi
        glist(nhead)%geo%latc     = zcad4(06) / radi
        glist(nhead)%geo%dlat     = zcad4(07)
        glist(nhead)%geo%dlon     = zcad4(08)
        glist(nhead)%geo%west     = zcad4(13) / radi
        glist(nhead)%geo%south    = zcad4(14) / radi
        glist(nhead)%geo%east     = zcad4(15) / radi
        glist(nhead)%geo%north    = zcad4(16) / radi
     ELSE
        WRITE(6,*)'Can not handle this cadre in get_cadre'
        CALL abort
     ENDIF

     IF (glist(nhead)%geo%west >    180._jprb ) glist(nhead)%geo%west    = glist(nhead)%geo%west    - 360._jprb
     IF (glist(nhead)%geo%east >    180._jprb ) glist(nhead)%geo%east    = glist(nhead)%geo%east    - 360._jprb
     IF (glist(nhead)%geo%projlon > 180._jprb ) glist(nhead)%geo%projlon = glist(nhead)%geo%projlon - 360._jprb
     IF (glist(nhead)%geo%lonc >    180._jprb ) glist(nhead)%geo%lonc    = glist(nhead)%geo%lonc    - 360._jprb

     IF ( TRIM(config) == '4JB' ) THEN
      WRITE(6,*)'NDLON=' ,glist(nhead)%geo%nlon
      WRITE(6,*)'NDGL='  ,glist(nhead)%geo%nlat
      WRITE(6,*)'NDLUX=' ,glist(nhead)%geo%nlon-glist(nhead)%geo%nlon_e
      WRITE(6,*)'NDGUX=' ,glist(nhead)%geo%nlat-glist(nhead)%geo%nlat_e
      WRITE(6,*)'ELON1=' ,glist(nhead)%geo%west
      WRITE(6,*)'ELAT1=' ,glist(nhead)%geo%south
      WRITE(6,*)'ELON2=' ,glist(nhead)%geo%east
      WRITE(6,*)'ELAT2=' ,glist(nhead)%geo%north
      WRITE(6,*)'ELON0=' ,glist(nhead)%geo%projlon
      WRITE(6,*)'ELAT0=' ,glist(nhead)%geo%projlat
      WRITE(6,*)'ELONC=' ,glist(nhead)%geo%lonc
      WRITE(6,*)'ELATC=' ,glist(nhead)%geo%latc
      WRITE(6,*)'EDELX=' ,glist(nhead)%geo%dlon
      WRITE(6,*)'EDELY=' ,glist(nhead)%geo%dlat
      WRITE(6,*)'NFLEV=' ,glist(nhead)%geo%nlev
      WRITE(6,*)'NSMAX=' ,glist(nhead)%geo%truncy
      WRITE(6,*)'NMSMAX=',glist(nhead)%geo%truncx
      WRITE(6,*)'AHALF=' ,glist(nhead)%ahalf
      WRITE(6,*)'BHALF=' ,glist(nhead)%bhalf
     ELSE
      geo = glist(nhead)%geo
      OPEN(10,STATUS='old')
      READ(10,*)geo%nlon,geo%nlat
      READ(10,*)geo%lonc,geo%latc
      READ(10,*)geo%projlon,geo%projlat
      READ(10,*)geo%truncx,geo%truncy
      READ(10,*)geo%nlon_e,geo%nlat_e
      READ(10,*)geo%dlon,geo%dlat
      CLOSE(10)
      geo%projlat2 = geo%projlat
      CALL same_geo(geo,glist(nhead)%geo,1.e-5_jprb, &
                    geo_diff,rot_diff,spec_diff)

      IF ( ANY((/geo_diff,rot_diff,spec_diff/)) ) CALL abort
      
     ENDIF

    CALL clear_cadre 

#endif

 CASE DEFAULT

    WRITE(6,*)'No such option in domain_prop ',TRIM(config)
    CALL abort

 END SELECT

END PROGRAM
