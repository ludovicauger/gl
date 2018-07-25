SUBROUTINE setup_readkey(nreadkey,npppkey,do_plev)

 !
 ! Setup readkey and pppkey depending on users choice
 ! Use exclkey to exclude keys
 !
 ! Ulf Andrae, SMHI, 2007 - 2011
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : gribkey,trans
 USE namelist_control, ONLY : readkey,pppkey,maxkey,printlev,         &
                              exclkey,maxekey,                        &
                              lpp_2d,lwrite_pponly,                   &
                              lignore_duplicates,outkey,              &
                              nobits_default,input_format,            &
                              mlevlist,maxl
 USE griblist,         ONLY : glist,print_gribkey,soft_check_key,     &
                              soft_check_key_name
 USE fa_and_grib,      ONLY : find_fa


 IMPLICIT NONE


 ! Input
 INTEGER(KIND=jpim), INTENT(INOUT) :: nreadkey,npppkey
 LOGICAL,            INTENT(INOUT) :: do_plev

 ! Local
 INTEGER(KIND=jpim)       :: i,j,k,nloop,nobits
 TYPE(gribkey) :: tmpkey(maxkey),key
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

 READKEY_TEST : IF ( tmpkey(1)%ppp  == -1 .AND.    &
                     tmpkey(1)%ttt  == -1 .AND.    &
                     tmpkey(1)%name == '#'      ) THEN

    !
    ! The readkey is not defined by user. Extract all data in file
    !

    IF (printlev > 1 ) WRITE(6,*)'Copy all fields from input file'

    j = 0
    DO i=1,glist%nkey

       ! Skip HIRLAM ASIMOF field
       IF ( glist%key(i)%ppp == 254 .AND. &
            glist%key(i)%lll == 65535 ) CYCLE

       use_key = .TRUE.

       ! Should we exclude this field?
       ! Check also e.g. SNNNTEMPERATURE
       ! For lazy namelist usage...

       IF ( TRIM(exclkey(1)%name) /= '#' ) THEN
         ctmp = TRIM(glist%key(i)%name)
         ctmp(2:4) = 'NNN'
         DO k=1,maxekey
          IF ( TRIM(exclkey(k)%name) == TRIM(glist%key(i)%name) .OR. &
               TRIM(exclkey(k)%name) == TRIM(ctmp             ) ) THEN
            use_key = .FALSE.
            EXIT
          ENDIF
         ENDDO
       ENDIF

       IF ( use_key ) THEN
          j = j + 1
          nobits=readkey(j)%nobits
          readkey(j) = glist%key(i)
          IF ( nobits /= -1 ) readkey(j)%nobits = nobits
          ctmp = 'Found:'
          IF (readkey(j)%name /= '#') ctmp = 'Found name:'//TRIM(readkey(j)%name)
          IF (printlev > 1 ) CALL print_gribkey(ctmp,readkey(j))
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

       IF (tmpkey(i)%name /='#' ) THEN

          !
          ! Search first by FA/lfi names
          ! Multilevel fields are expanded
          !

          IF ( tmpkey(i)%name(1:4) == 'SNNN' ) THEN
          !IF ( tmpkey(i)%ttt == 109 .AND. tmpkey(i)%lll == -1 ) THEN
             nloop = glist%geo%nlev
             IF ( ALL( mlevlist == -1 )  ) THEN
                IF ( glist%geo%nlev > maxl ) THEN
                   WRITE(6,*)'Number of levels > maxl, increase maxl'
                   CALL ABORT
                ENDIF
                DO j=1,nloop
                   mlevlist(j) = j
                ENDDO
             ENDIF
          ELSE
             nloop = 1
          ENDIF

          DO j=1,nloop

            IF ( nloop > 1 .AND. .NOT. ANY(mlevlist == j) ) CYCLE

            key = tmpkey(i)
            IF ( nloop > 1 ) THEN
              key%lll = j
              WRITE(key%name(2:4),'(I3.3)')j
            ENDIF

            CALL find_fa(key%name,t)
            key%ggg = t%tab
            key%ppp = t%par
            key%lll = t%lev
            key%ttt = t%typ
            key%tri = t%tri

            CALL soft_check_key_name(key,glist%key,glist%nkey)

            IF (key%pos == -1 ) THEN
              CALL soft_check_key(key,glist%key,glist%nkey)
              IF (key%pos == -1 ) THEN
               CALL print_gribkey('Not found in file',key)
              ENDIF
            ENDIF

            IF (key%pos /= -1 ) THEN
               ctmp = 'Found name '//TRIM(key%name)
               IF (printlev > 0 ) CALL print_gribkey(ctmp,key)
               nreadkey = nreadkey + 1 
               readkey(nreadkey) = key
               IF ( readkey(nreadkey)%nobits == -1 ) &
                  readkey(nreadkey)%nobits = glist%key(readkey(nreadkey)%pos)%nobits
            ENDIF
          ENDDO

       ELSEIF (tmpkey(i)%ppp > 0 ) THEN

          !
          ! Search by GRIB parameters and expand multilevel fields
          !

          IF ( tmpkey(i)%ttt == 109 .AND. tmpkey(i)%lll == -1 ) THEN
             nloop = glist%geo%nlev
             IF ( ALL( mlevlist == -1 )  ) THEN
                IF ( glist%geo%nlev > maxl ) THEN
                   WRITE(6,*)'Number of levels > maxl, increase maxl'
                   CALL ABORT
                ENDIF
                DO j=1,nloop
                   mlevlist(j) = j
                ENDDO
             ENDIF
          ELSE
             nloop = 1
          ENDIF

          DO j=1,nloop

             IF ( nloop > 1 ) tmpkey(i)%lll = j
             IF ( nloop > 1 .AND. .NOT. ANY(mlevlist == j) ) CYCLE

             CALL soft_check_key(tmpkey(i),glist%key,glist%nkey)

             IF (tmpkey(i)%pos == -1 ) THEN
                CALL print_gribkey('Not found in file',tmpkey(i))
             ELSE
                IF (printlev > 0 ) CALL print_gribkey('Found parameter',tmpkey(i))
                nreadkey = nreadkey + 1 
                readkey(nreadkey) = tmpkey(i)
                IF ( readkey(nreadkey)%nobits == -1 ) &
                     readkey(nreadkey)%nobits = glist%key(readkey(nreadkey)%pos)%nobits
                IF ( readkey(nreadkey)%name == '#' ) &
                     readkey(nreadkey)%name = glist%key(readkey(nreadkey)%pos)%name
             ENDIF

          ENDDO

       ELSEIF (tmpkey(i)%ttt > 0 ) THEN

          !
          ! Search by GRIB level types
          ! This allows us to easily copy parts of a gribfile
          !

          DO j=1,glist%nkey
             IF ( glist%key(j)%ttt == tmpkey(i)%ttt ) THEN
                nreadkey = nreadkey + 1 
                nobits = readkey(nreadkey)%nobits
                readkey(nreadkey) = glist%key(j)
                IF ( nobits /= -1 ) readkey(nreadkey)%nobits = nobits
                readkey(nreadkey)%lwrite = tmpkey(i)%lwrite
                IF (printlev > 0 ) CALL print_gribkey('Found levtype',readkey(nreadkey))
             ENDIF
          ENDDO

       ENDIF

    ENDDO MAXKEY_LOOP

 ENDIF READKEY_TEST

 ! 
 ! Check variables to be postprocessed
 !

 npppkey = 0
 IF (pppkey(1)%ppp /= -1 .OR. lpp_2d .OR. ANY(pppkey%name /= '#')) THEN

    j = 0
    DO i=1,maxkey

       IF( pppkey(i)%ppp == -1 .AND. pppkey(i)%name == '#' ) EXIT

       IF ( ( pppkey(i)%ttt == 109 .AND.pppkey(i)%lll == -1 ) .OR. &
              pppkey(i)%name(1:4) == 'SNNN' ) THEN
          nloop = glist%geo%nlev
       ELSE
          nloop = 1
       ENDIF

       IF ( pppkey(i)%name /= '#' ) THEN
          
       CALL find_fa(pppkey(i)%name,t)
          IF ( t%par > 0 ) THEN
             pppkey(i)%ggg = t%tab
             pppkey(i)%ppp = t%par
             pppkey(i)%lll = t%lev
             pppkey(i)%ttt = t%typ
             pppkey(i)%tri = t%tri
          ENDIF
       ENDIF

       DO k=1,nloop
          j = j + 1

          readkey(nreadkey+j)        = readkey(1)

          IF ( nloop == 1 ) THEN
             readkey(nreadkey+j)%lll    = pppkey(i)%lll
          ELSE
             readkey(nreadkey+j)%lll    = k
          ENDIF

          IF (  pppkey(i)%ggg /= -1 ) &
          readkey(nreadkey+j)%ggg    = pppkey(i)%ggg
          readkey(nreadkey+j)%ppp    = pppkey(i)%ppp
          readkey(nreadkey+j)%ttt    = pppkey(i)%ttt
          readkey(nreadkey+j)%tri    = pppkey(i)%tri
          readkey(nreadkey+j)%pos    = -1
          readkey(nreadkey+j)%lwrite = pppkey(i)%lwrite
          readkey(nreadkey+j)%nobits = pppkey(i)%nobits
          readkey(nreadkey+j)%nnn    = pppkey(i)%nnn
          readkey(nreadkey+j)%f0     = pppkey(i)%f0 

          IF ( pppkey(i)%name /= '#' .AND. nloop > 1 ) THEN
            readkey(nreadkey+j)%name = pppkey(i)%name
            WRITE(readkey(nreadkey+j)%name(2:4),'(I3.3)') k
          ELSE
            readkey(nreadkey+j)%name = pppkey(i)%name
          ENDIF

          IF (printlev > 1 ) CALL print_gribkey('NEW KEY:',readkey(nreadkey+j))

       ENDDO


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

 IF ( outkey%nobits == -1 ) THEN
    DO j=1,npppkey+nreadkey
       IF ( readkey(j)%nobits == -1 ) &
            readkey(j)%nobits = nobits_default
    ENDDO
 ELSE
    readkey(:)%nobits = outkey%nobits
 ENDIF

 IF ( npppkey > 0 ) THEN

   !
   ! Check if postp_pressure_levels should be called
   !

   DO j=1,npppkey
    ! No post-processing of pressure levels for lfi files only having surface/soil fields
    if ((TRIM(input_format) == 'LFI') .or. (TRIM(input_format) == 'lfi')) EXIT
    k=j+nreadkey

    ! Check if the requested parameter is in the file
    ! Only suggest to do_plev if it is not
    CALL soft_check_key(readkey(k),glist%key,glist%nkey)

    IF ( readkey(k)%pos == -1 ) THEN

      do_plev = &
              ( readkey(k)%ttt == 125 .OR.      &
                readkey(k)%ppp == 006 .OR.      &
                readkey(k)%ppp == 017 .OR.      &
                readkey(k)%ppp == 040 .OR.      &
                readkey(k)%ppp == 052 .OR.      &
              ( readkey(k)%ppp == 001 .AND.     &  
                readkey(k)%ttt == 109 ).OR.     &
              ( readkey(k)%ppp == 001 .AND.     &  
                readkey(k)%lll == 000 .AND.     &  
                readkey(k)%ttt == 103 ).OR.     &
                readkey(k)%ttt == 100  .AND.    &
                .NOT. (readkey(k)%ppp == 32  .OR.  &
                       readkey(k)%ppp == 31))

      IF ( do_plev ) EXIT

    ELSE
      ! Reset pointer to force checking
      readkey(k)%pos = -1 
    ENDIF

   ENDDO

 ENDIF

 IF ( .NOT. lignore_duplicates ) CALL cross_check_readkey(nreadkey,readkey)

 IF (printlev > 0 ) WRITE(6,*)
 IF (printlev > 0 ) WRITE(6,*)'Done setup_readkey'
 IF (printlev > 0 ) WRITE(6,*)

 RETURN

END SUBROUTINE setup_readkey
