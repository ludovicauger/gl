SUBROUTINE setup_readkey(gid,nreadkey,npppkey,do_plev)

 !
 ! Setup readkey and pppkey depending on users choice
 ! Use exclkey to exclude keys
 !
 ! Ulf Andrae, SMHI, 2007
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : grib_api_key,trans
 USE namelist_control, ONLY : readkey,pppkey,maxkey,printlev,         &
                              exclkey,maxekey,                        &
                              lpp_2d,lwrite_pponly,                   &
                              lignore_duplicates,outkey,              &
                              nobits_default,input_format
 USE grib_api_list,    ONLY : glist,soft_check_key
 USE fa_and_grib,      ONLY : find_fa


 IMPLICIT NONE


 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: gid
 INTEGER(KIND=jpim), INTENT(INOUT) :: nreadkey,npppkey
 LOGICAL,            INTENT(INOUT) :: do_plev

 ! Local
 INTEGER(KIND=jpim)       :: i,j,k,nloop,nobits
 TYPE(grib_api_key) :: tmpkey(maxkey)
 TYPE(trans)   :: t

 CHARACTER(LEN=30) :: ctmp = ' '

 LOGICAL :: use_key

 ! ----------------------------------------------------------

 ! Copy the input to tmp array
 DO i=1,maxkey
    tmpkey(i) = readkey(i)
 ENDDO

 ! Turn of output if pponly is requested
 IF ( lwrite_pponly ) THEN
    tmpkey(:)%lwrite = .FALSE.
 ENDIF
 
 !
 ! Setup read list according to readkey
 !

 READKEY_TEST : IF ( tmpkey(1)%shortname == '#' .AND.    &
                     tmpkey(1)%levtype   == '#' .AND.    &
                     tmpkey(1)%faname      == '#'      ) THEN

    !
    ! readkey is not defined by user. Extract all data in file
    !

    IF (printlev > 1 ) WRITE(6,*)'Copy all fields from input file'

    j = 0
    DO i=1,glist(gid)%nkey

       IF ( glist(gid)%key(i)%shortname == 'asimof' ) CYCLE
       use_key = .TRUE.

       ! Should we exclude this field?
       ! Check also e.g. SNNNTEMPERATURE
       ! For lazy namelist usage...

       IF ( TRIM(exclkey(1)%faname) /= '#' ) THEN
         ctmp = TRIM(glist(gid)%key(i)%faname)
         ctmp(2:4) = 'NNN'
         DO k=1,maxekey
          IF ( TRIM(exclkey(k)%faname) == TRIM(glist(gid)%key(i)%faname) .OR. &
               TRIM(exclkey(k)%faname) == TRIM(ctmp             ) ) THEN
            use_key = .FALSE.
            EXIT
          ENDIF
         ENDDO
       ENDIF

       IF ( use_key ) THEN
          j = j + 1
          nobits=readkey(j)%nbit
          readkey(j) = glist(gid)%key(i)
          IF ( nobits /= -1 ) readkey(j)%nbit = nobits
          IF (printlev > 1 ) CALL print_grib_api_key('Found:',readkey(j))
       ENDIF
    ENDDO
    nreadkey = j

    IF ( lwrite_pponly ) THEN
       readkey(1:nreadkey)%lwrite = .FALSE.
    ENDIF

 ELSE

    !
    ! readkey is defined by user. Extract requested data
    !

    IF (printlev > 1 ) WRITE(6,*)'Copy selected fields from input file'

    nreadkey = 0
    MAXKEY_LOOP : DO i=1,maxkey

       IF (tmpkey(i)%faname /='#' ) THEN

          !
          ! Search first by FA/lfi names
          !

          CALL find_fa(tmpkey(i)%faname,t)
          tmpkey(i)%t2v = t%t2v
          tmpkey(i)%shortname = t%shortname
          tmpkey(i)%level = t%level
          tmpkey(i)%levtype = t%levtype

          CALL soft_check_key(tmpkey(i),glist(gid)%key,glist(gid)%nkey)

          IF (tmpkey(i)%pos == -1 ) THEN
             CALL print_grib_api_key('Not found in file',tmpkey(i))
          ELSE
             ctmp = 'Found name '//TRIM(tmpkey(i)%faname)
             IF (printlev > 0 ) CALL print_grib_api_key(ctmp,tmpkey(i))
             nreadkey = nreadkey + 1 
             readkey(nreadkey) = tmpkey(i)
             IF ( readkey(nreadkey)%nbit == -1 ) &
                  readkey(nreadkey)%nbit = glist(gid)%key(readkey(nreadkey)%pos)%nbit
          ENDIF

       ELSEIF (tmpkey(i)%shortname /= '#' ) THEN

          !
          ! Search by GRIB parameters
          !

          IF ( tmpkey(i)%levtype == 'hybrid' .AND. tmpkey(i)%level == -1 ) THEN
             nloop = glist(gid)%geo%nlev
          ELSE
             nloop = 1
          ENDIF

          DO j=1,nloop

             IF ( nloop > 1 ) tmpkey(i)%level = j

             CALL soft_check_key(tmpkey(i),glist(gid)%key,glist(gid)%nkey)

             IF (tmpkey(i)%pos == -1 ) THEN
                CALL print_grib_api_key('Not found in file',tmpkey(i))
             ELSE
                IF (printlev > 0 ) CALL print_grib_api_key('Found parameter',tmpkey(i))
                nreadkey = nreadkey + 1 
                readkey(nreadkey) = tmpkey(i)
                IF ( readkey(nreadkey)%nbit == -1 ) &
                     readkey(nreadkey)%nbit = glist(gid)%key(readkey(nreadkey)%pos)%nbit
                IF ( readkey(nreadkey)%faname == '#' ) &
                     readkey(nreadkey)%faname = glist(gid)%key(readkey(nreadkey)%pos)%faname
             ENDIF

          ENDDO

       ELSEIF (tmpkey(i)%levtype /= '#' ) THEN

          !
          ! Search by GRIB level types
          ! This allows us to easily copy parts of a gribfile
          !

          DO j=1,glist(gid)%nkey
             IF ( glist(gid)%key(j)%levtype == tmpkey(i)%levtype ) THEN
                nreadkey = nreadkey + 1 
                nobits = readkey(nreadkey)%nbit
                readkey(nreadkey) = glist(gid)%key(j)
                IF ( nobits /= -1 ) readkey(nreadkey)%nbit = nobits
                readkey(nreadkey)%lwrite = tmpkey(i)%lwrite
                IF (printlev > 0 ) CALL print_grib_api_key('Found levtype',readkey(nreadkey))
             ENDIF
          ENDDO

       ENDIF

    ENDDO MAXKEY_LOOP

 ENDIF READKEY_TEST

 ! 
 ! Check variables to be postprocessed
 !

 npppkey = 0
 IF (pppkey(1)%shortname /= '#' .OR. lpp_2d ) THEN

    ! This is a special treatment for caclulations in flux
    IF ( pppkey(1)%shortname == '#' .AND. lpp_2d ) THEN
       pppkey(1:glist(gid)%geo%nlev)%shortname ='w'
       pppkey(1:glist(gid)%geo%nlev)%levtype = 'hybrid'
       DO j=1,glist(gid)%geo%nlev
          pppkey(j)%level = j
       ENDDO
    ENDIF
 
    j = 0
    DO i=1,maxkey
       IF( pppkey(i)%shortname == '#' ) EXIT

       IF ( pppkey(i)%levtype == 'hybrid' .AND.pppkey(i)%level == -1 ) THEN
          nloop = glist(gid)%geo%nlev
       ELSE
          nloop = 1
       ENDIF

       DO k=1,nloop
          j = j + 1

          readkey(nreadkey+j)        = readkey(1)

          IF ( nloop == 1 ) THEN
             readkey(nreadkey+j)%level    = pppkey(i)%level
          ELSE
             readkey(nreadkey+j)%level    = k
          ENDIF

          IF (  pppkey(i)%t2v /= -1 ) &
          readkey(nreadkey+j)%t2v    = pppkey(i)%t2v
          readkey(nreadkey+j)%shortname    = pppkey(i)%shortname
          readkey(nreadkey+j)%levtype    = pppkey(i)%levtype
          readkey(nreadkey+j)%pos    = -1
          readkey(nreadkey+j)%faname   = '#'
          readkey(nreadkey+j)%lwrite = pppkey(i)%lwrite
          readkey(nreadkey+j)%nbit = pppkey(i)%nbit

       ENDDO

       IF (printlev > 1 ) CALL print_grib_api_key('NEW KEY:',readkey(nreadkey+j))

    ENDDO
    npppkey = j

    IF ( npppkey + nreadkey > maxkey ) THEN
       WRITE(6,*)'Increase maxkey to ', nreadkey,npppkey,npppkey+nreadkey
       CALL abort
    ENDIF
 ENDIF

 do_plev = .FALSE.

 !
 ! Check packing if not set
 !

 IF ( outkey%nbit == -1 ) THEN
    DO j=1,npppkey+nreadkey
       IF ( readkey(j)%nbit == -1 ) &
            readkey(j)%nbit = nobits_default
    ENDDO
 ELSE
    readkey(:)%nbit = outkey%nbit
 ENDIF

 IF ( npppkey > 0 ) THEN

   !
   ! Check if postp_pressure_levels should be called
   !

   DO j=1,npppkey
    ! No post-processing of pressure levels for lfi files only having surface/soil fields
    if ((TRIM(input_format) == 'LFI') .or. (TRIM(input_format) == 'lfi')) EXIT
    k=j+nreadkey

    do_plev = ( readkey(k)%levtype == 'heightAboveGround' .OR.      &
                readkey(k)%shortname == 'z' .OR.      &
                readkey(k)%shortname == 'td' .OR.      &
                readkey(k)%shortname == 'rh' .OR.      &
              ( readkey(k)%shortname == 'ps' .AND.     &  
                readkey(k)%level == 000 .AND.     &  
                readkey(k)%levtype == 'heightAboveGround' ).OR.     &
                readkey(k)%levtype == 'isobaricInhPa'  .AND.    &
                .NOT. (readkey(k)%shortname == '32'  .OR.  &
                       readkey(k)%shortname == '31'))

    IF ( do_plev ) EXIT

   ENDDO

 ENDIF

 IF ( .NOT. lignore_duplicates ) CALL cross_check_readkey(nreadkey,readkey)

 IF (printlev > 0 ) WRITE(6,*)
 IF (printlev > 0 ) WRITE(6,*)'Done setup_readkey'
 IF (printlev > 0 ) WRITE(6,*)

 RETURN

END SUBROUTINE setup_readkey
