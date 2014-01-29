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
 ! Ulf Andrae, SMHI, 2009
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE fa_and_grib
 USE konstants, ONLY : ini_constants
 USE griblist
 USE namelist_control
 USE interpol
 USE konstants, ONLY : gravit,refpres,rho,radi
#ifdef ALADIN
 USE cadre
#endif

 IMPLICIT NONE

 ! External
 INTEGER(KIND=jpim) :: iargc

 ! Local
 
 INTEGER, PARAMETER :: nunit = 9

 INTEGER(KIND=jpim) :: numarg,klun,ierr,     &
            iminlat,iminlon,      &
            imaxlat,imaxlon,      &
            i,j

 REAL(KIND=jprb) :: hgt_low_mlev

 LOGICAL :: found_namelist

 CHARACTER(LEN=200) :: file = ' ',flag = ' ',config = ' ', field_list = ' '
 CHARACTER(LEN=20) :: field

 REAL(KIND=jprb), ALLOCATABLE :: fld(:,:)

 TYPE(gribkey) :: key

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

 ! Setup translations and turn off warnings and diagnostics
 
 CALL ini_constants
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

    SELECT CASE(TRIM(flag))
#ifdef ALADIN
       CASE('-4JB')
         config = TRIM(flag(2:))
         do_clear_cadre = .FALSE.
#endif
       CASE('-MAX_EXT','-LOW_LEFT',            &
            '-DTG',                            &
            '-DATE','-LATLON','-LATLON2',      &
            '-QCHECK','-NHCHECK',              &
            '-EKF_OFFLINE')
         config = TRIM(flag(2:))
       CASE('-NLEV')
         qgropen = .TRUE.
         config = TRIM(flag(2:))
       CASE('-c')
          config = 'CHECK_FIELD'
          i = i+1
          CALL getarg(i,field_list)
       CASE('-f')
          input_format = 'FA'
       CASE('-l')
          input_format = 'LFI'
       CASE('-n')
          found_namelist = .TRUE.
   
          i = i+1
          CALL getarg(i,flag)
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

    i = i + 1

 ENDDO ARG_LOOP

 ! Open GRIB/FA/lfi file
 CALL aopen(klun,file)
 
 SELECT CASE(TRIM(config))
 
 CASE('CHECK_FIELD')

 OPEN(nunit,FILE=field_list,IOSTAT=ierr)
 
 READ_LOOP : DO
    READ(nunit,*,IOSTAT=ierr)field
    
    IF ( ierr /= 0 ) EXIT READ_LOOP
     
    DO i=1,glist%nkey
      IF ( TRIM(glist%key(i)%name) == TRIM(field) ) CYCLE READ_LOOP
    ENDDO
    WRITE(6,*)TRIM(field)
 ENDDO READ_LOOP

 CLOSE(nunit)

 CASE('QCHECK')

    DO i=1,glist%nkey
      IF ( TRIM(glist%key(i)%name) == 'S001HUMI.SPECIFI' ) THEN
         WRITE(6,*) glist%key(i)%nnn
         EXIT
      ENDIF
    ENDDO
    
 CASE('NHCHECK')

    j = 0 
    DO i=1,glist%nkey
      IF ( TRIM(glist%key(i)%name) == 'S001VERTIC.DIVER' ) THEN
         j = 1
         EXIT
      ENDIF
    ENDDO
    WRITE(6,*) j
    
 CASE('MAX_EXT')

    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(glist%geo,glist%geo)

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
 
 CASE('NLEV')

    WRITE(6,'(I3.3)')glist%geo%nlev

 CASE('LOW_LEFT')

    WRITE(6,*)glist%geo%west
    WRITE(6,*)glist%geo%south
 CASE('DTG')

    i=1
    IF ( glist%key(2)%yy /= 0 ) i=2
    WRITE(6,'(I8.8,I2.2)')glist%key(i)%yy*10000 +&
                          glist%key(i)%mm*100   +&
                          glist%key(i)%dd,&
                          glist%key(i)%hh

 CASE('DATE')

    i=1
    IF ( glist%key(2)%yy /= 0 ) i=2
    WRITE(6,'(A,I4.4)')'YEAR   ',glist%key(i)%yy
    WRITE(6,'(A,I2.2)')'MONTH  ',glist%key(i)%mm
    WRITE(6,'(A,I2.2)')'DAY    ',glist%key(i)%dd
    WRITE(6,'(A,I2.2)')'HOUR   ',glist%key(i)%hh
    WRITE(6,'(A,I2.2)')'MINUTE ',glist%key(i)%mn
    WRITE(6,'(A,I2.2)')'LL     ',glist%key(i)%ff

 CASE('LATLON')

    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(glist%geo,glist%geo)

    DO j=1,glist%geo%nlat
       DO i=1,glist%geo%nlon
          WRITE(6,*)lat(i,j),lon(i,j)
       ENDDO
    ENDDO

 CASE('LATLON2')

    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(glist%geo,glist%geo)

    OPEN(FILE='lat.dat',UNIT=20)

    DO j=1,glist%geo%nlat
       WRITE(20,*)lat(:,j)
    ENDDO

    CLOSE(20)
    OPEN(FILE='lon.dat',UNIT=20)

    DO j=1,glist%geo%nlat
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
    CALL setup_interpol(glist%geo,glist%geo)

    ALLOCATE(fld(glist%geo%nlon,glist%geo%nlat))
    key%name='ZS'
    CALL aread(klun,glist%geo%nlon,glist%geo%nlat,key,fld)

    WRITE(6,*)glist%geo%nlon*glist%geo%nlat
    WRITE(6,*)2
    WRITE(6,*)3600._jprb
    WRITE(6,*)outkey%yy
    WRITE(6,*)outkey%mm
    WRITE(6,*)outkey%dd
    WRITE(6,*)outkey%hh
    DO j=1,glist%geo%nlat
       DO i=1,glist%geo%nlon
          WRITE(6,*)lat(i,j),lon(i,j),fld(i,j),hgt_low_mlev,hgt_low_mlev
       ENDDO
    ENDDO

    CALL clear_interpol

#ifdef ALADIN
 CASE('4JB')

    !
    ! Reextract and print domain information to be 
    ! used in festat
    !

    IF ( input_format /= 'FA' ) THEN
      WRITE(6,*)'Cannot extract this information from this input format:',input_format
      CALL abort
    ENDIF 
     IF ( ABS(zcad4(15)-zcad4(16)) < 1.e-3_jprb .AND.      &
             (zcad4(15) > 0.0_jprb .OR. zcad4(16) > 0.0_jprb )) THEN

        ! Old file format

        glist%geo%lonc     = zcad4(02) / radi
        glist%geo%latc     = zcad4(03) / radi
        glist%geo%west     = zcad4(04) / radi
        glist%geo%south    = zcad4(05) / radi
        glist%geo%east     = zcad4(06) / radi
        glist%geo%north    = zcad4(07) / radi
        glist%geo%projlon  = zcad4(08) / radi
        glist%geo%projlat  = zcad4(09) / radi
        glist%geo%projlat2 = zcad4(09) / radi
        glist%geo%dlat     = zcad4(15)
        glist%geo%dlon     = zcad4(16)

      ELSEIF ( ABS(zcad4(07)-zcad4(08)) < 1.e-2_jprb) THEN

        ! New file format

        glist%geo%projlon  = zcad4(03) / radi
        glist%geo%projlat  = zcad4(04) / radi
        glist%geo%projlat2 = zcad4(04) / radi
        glist%geo%lonc     = zcad4(05) / radi
        glist%geo%latc     = zcad4(06) / radi
        glist%geo%dlat     = zcad4(07)
        glist%geo%dlon     = zcad4(08)
        glist%geo%west     = zcad4(13) / radi
        glist%geo%south    = zcad4(14) / radi
        glist%geo%east     = zcad4(15) / radi
        glist%geo%north    = zcad4(16) / radi
     ELSE
        WRITE(6,*)'Can not handle this cadre in get_cadre'
        CALL abort
     ENDIF

     IF (glist%geo%west >    180._jprb ) glist%geo%west    = glist%geo%west    - 360._jprb
     IF (glist%geo%east >    180._jprb ) glist%geo%east    = glist%geo%east    - 360._jprb
     IF (glist%geo%projlon > 180._jprb ) glist%geo%projlon = glist%geo%projlon - 360._jprb
     IF (glist%geo%lonc >    180._jprb ) glist%geo%lonc    = glist%geo%lonc    - 360._jprb

    WRITE(6,*)'NDLON=' ,glist%geo%nlon
    WRITE(6,*)'NDLAT=' ,glist%geo%nlat
    WRITE(6,*)'NDLUX=' ,glist%geo%nlon-glist%geo%nlon_e
    WRITE(6,*)'NDGUX=' ,glist%geo%nlat-glist%geo%nlat_e
    WRITE(6,*)'ELON1=' ,glist%geo%west
    WRITE(6,*)'ELAT1=' ,glist%geo%south
    WRITE(6,*)'ELON2=' ,glist%geo%east
    WRITE(6,*)'ELAT2=' ,glist%geo%north
    WRITE(6,*)'ELON0=' ,glist%geo%projlon
    WRITE(6,*)'ELAT0=' ,glist%geo%projlat
    WRITE(6,*)'ELONC=' ,glist%geo%lonc
    WRITE(6,*)'ELATC=' ,glist%geo%latc
    WRITE(6,*)'PPL='   ,glist%geo%nlat*glist%geo%dlat/1000._JPRB
    WRITE(6,*)'PPDELTAX=' ,glist%geo%dlat/1000._JPRB
    WRITE(6,*)'NFLEV=' ,glist%geo%nlev
    WRITE(6,*)'NSMAX=' ,glist%geo%truncy
    WRITE(6,*)'NMSMAX=',glist%geo%truncx
    WRITE(6,*)'AHALF=' ,glist%ahalf
    WRITE(6,*)'BHALF=' ,glist%bhalf

    CALL clear_cadre 

#endif

 CASE DEFAULT

    WRITE(6,*)'No such option in domain_prop ',TRIM(config)
    CALL abort

 END SELECT

END 
