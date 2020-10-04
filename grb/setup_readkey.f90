SUBROUTINE setup_readkey(gid,nreadkey,npppkey,do_plev)

 !
 ! Setup readkey and pppkey depending on users choice
 ! Use exclkey to exclude keys
 !
 ! Ulf Andrae, SMHI, 2007 - 2011
 !

 USE glkind,           ONLY : jpim
 USE typez,            ONLY : grib_api_key,trans
 USE namelist_control, ONLY : readkey,pppkey,maxkey,printlev,         &
                              exclkey,maxekey,                        &
                              lpp_2d,lwrite_pponly,                   &
                              lignore_duplicates,outkey,              &
                              nobits_default,input_format,            &
                              mlevlist,maxl,output_format
 USE grib_api_list,    ONLY : glist,soft_check_key,soft_check_key_name, &
                              lmakemean, print_grib_api_key
 USE fa_and_grib,      ONLY : fill_grib_info,find_fa
 USE grib_api, ONLY : grib_new_from_samples,grib_set,grib_release


 IMPLICIT NONE


 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: gid
 INTEGER(KIND=jpim), INTENT(INOUT) :: nreadkey,npppkey
 LOGICAL,            INTENT(INOUT) :: do_plev

 ! Local
 INTEGER(KIND=jpim)       :: i,j,k,nloop,nobits,tid
 TYPE(grib_api_key) :: tmpkey(maxkey),key
 TYPE(trans)   :: t

 CHARACTER(LEN=30) :: ctmp = ' '

 LOGICAL :: use_key,llmakemean

 ! ----------------------------------------------------------

 llmakemean=lmakemean
 lmakemean=.FALSE.

! Clone a GRIB1 message from a suitable example
 CALL grib_new_from_samples(tid,'GRIB1')
 CALL grib_set(tid,'centre',glist(gid)%geo%center)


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
                     tmpkey(1)%pid       == -1  .AND.    &
                     tmpkey(1)%levtype   == '#' .AND.    &
                     tmpkey(1)%faname    == '#'      ) THEN

    !
    ! The readkey is not defined by user. Extract all data in file
    !

    IF (printlev > 1 ) WRITE(6,*)'Copy all fields from input file'

    j = 0
    DO i=1,glist(gid)%nkey

       ! Skip HIRLAM ASIMOF field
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
               TRIM(exclkey(k)%faname) == TRIM(ctmp                    ) .OR. &
               TRIM(exclkey(k)%faname) == ctmp(1:4)                    ) THEN
            use_key = .FALSE.
            EXIT
          ENDIF
         ENDDO
       ENDIF

       IF ( use_key ) THEN
          j = j + 1
          nobits=readkey(j)%nbit
          readkey(j)     = glist(gid)%key(i)
          readkey(j)%pos = j
          IF ( nobits /= -1 ) readkey(j)%nbit = nobits
          IF (printlev > 1 ) THEN
           ctmp = 'Found:'
           IF ( readkey(j)%faname /= '#' ) &
           ctmp = TRIM(ctmp)//TRIM(readkey(j)%faname)//'>'
           CALL print_grib_api_key(ctmp,readkey(j))
          ENDIF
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
          ! Multilevel fields are expanded
          !

          IF ( tmpkey(i)%faname(1:4) == 'SNNN' ) THEN
             nloop = glist(gid)%geo%nlev
             IF ( ALL( mlevlist == -1 )  ) THEN
                IF ( glist(gid)%geo%nlev > maxl ) THEN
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
              key%level = j
              WRITE(key%faname(2:4),'(I3.3)')j
            ENDIF

            CALL fill_grib_info(tid,key)
            CALL soft_check_key_name(key,glist(gid)%key,glist(gid)%nkey)

            IF (key%pos == -1 ) THEN
              CALL print_grib_api_key('Not found in file',tmpkey(i))
            ELSE
              ctmp = 'Found name '//TRIM(key%faname)//':'
              IF (printlev > 0 ) CALL print_grib_api_key(ctmp,key)
              nreadkey = nreadkey + 1 
              readkey(nreadkey) = key
              IF ( readkey(nreadkey)%nbit == -1 ) &
                   readkey(nreadkey)%nbit = glist(gid)%key(readkey(nreadkey)%pos)%nbit
            ENDIF
          ENDDO

       ELSEIF (tmpkey(i)%shortname /= '#' .OR. &
               tmpkey(i)%pid       /= -1 ) THEN

          !
          ! Search by GRIB parameters and expand multilevel fields
          !

          IF ( tmpkey(i)%levtype == 'hybrid' .AND. tmpkey(i)%level == -1 ) THEN
             nloop = glist(gid)%geo%nlev
             IF ( ALL( mlevlist == -1 )  ) THEN
                IF ( glist(gid)%geo%nlev > maxl ) THEN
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

             IF ( nloop > 1 ) tmpkey(i)%level = j
             IF ( nloop > 1 .AND. .NOT. ANY(mlevlist == j) ) CYCLE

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
 IF (pppkey(1)%shortname /= '#' .OR. lpp_2d .OR. ANY(pppkey%faname /= '#')) THEN

    j = 0
    DO i=1,maxkey

       IF( pppkey(i)%shortname == '#' .AND. &
           pppkey(i)%faname    == '#' .AND. &
           pppkey(i)%pid       == -1 ) EXIT

       IF ( pppkey(i)%levtype == 'hybrid' .AND.pppkey(i)%level == -1 ) THEN
          nloop = glist(gid)%geo%nlev
       ELSE
          nloop = 1
       ENDIF

       IF ( pppkey(i)%faname /= '#' ) THEN
         CALL find_fa(pppkey(i)%faname,t)
         IF ( t%pid > 0 ) THEN
           pppkey(i)%t2v     = t%t2v
           pppkey(i)%pid     = t%pid
           pppkey(i)%level   = t%level
           pppkey(i)%levtype = t%levtype
           pppkey(i)%tri     = t%tri
         ENDIF
       ENDIF

       CALL is_this_a_vector_field(pppkey(i))

       DO k=1,nloop
          j = j + 1

          readkey(nreadkey+j)                  = readkey(1)

          IF ( nloop == 1 ) THEN
             readkey(nreadkey+j)%level         = pppkey(i)%level
          ELSE
             readkey(nreadkey+j)%level         = k
          ENDIF

          IF (  pppkey(i)%t2v /= -1 ) &
          readkey(nreadkey+j)%t2v              = pppkey(i)%t2v
          readkey(nreadkey+j)%shortname        = pppkey(i)%shortname
          readkey(nreadkey+j)%levtype          = pppkey(i)%levtype
          readkey(nreadkey+j)%pid              = pppkey(i)%pid
          readkey(nreadkey+j)%tri              = pppkey(i)%tri
          IF ( pppkey(i)%startstep /= -1) THEN
            readkey(nreadkey+j)%startstep      = pppkey(i)%startstep
          ELSE
            readkey(nreadkey+j)%startstep      = 0
          ENDIF
          readkey(nreadkey+j)%pos              = -1
          readkey(nreadkey+j)%lwrite           = pppkey(i)%lwrite
          readkey(nreadkey+j)%nbit             = pppkey(i)%nbit
          readkey(nreadkey+j)%nnn              = pppkey(i)%nnn
          readkey(nreadkey+j)%desc             = pppkey(i)%desc
          readkey(nreadkey+j)%unit             = pppkey(i)%unit
          readkey(nreadkey+j)%uvrelativetogrid = pppkey(i)%uvrelativetogrid

          IF ( pppkey(i)%faname /= '#' .AND. nloop > 1 ) THEN
            readkey(nreadkey+j)%faname         = pppkey(i)%faname
            WRITE(readkey(nreadkey+j)%faname(2:4),'(I3.3)') k
          ELSE
            readkey(nreadkey+j)%faname         = pppkey(i)%faname
          ENDIF

       IF (printlev > 1 ) CALL print_grib_api_key('NEW KEY:',readkey(nreadkey+j))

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

    do_plev = ( ( readkey(k)%levtype == 'heightAboveGroundHighPrecision' .OR.      &
                ( readkey(k)%levtype == 'heightAboveSea' .AND. &
                  readkey(k)%level   /= 0 ) .OR.      &
                ( readkey(k)%levtype == 'heightAboveGround' .AND. &
                  readkey(k)%level   /= 0 ) .OR.      &
                  readkey(k)%shortname == 'h'  .OR.      &
                  readkey(k)%shortname == 'z'  .OR.      &
                  readkey(k)%shortname == 'td' .OR.      &
                  readkey(k)%shortname == 'r'  .OR.      &
                  readkey(k)%shortname == 'w'  .OR.      &
                ( readkey(k)%shortname == 'pres' .AND.     &  
                  readkey(k)%level == 000 .AND.     &  
                  readkey(k)%levtype == 'heightAboveSea' ).OR.     &
                  readkey(k)%levtype == 'isobaricInhPa' ) .AND.    &
                .NOT. (readkey(k)%shortname == 'wdir'  .OR. &
                       readkey(k)%shortname == 'fg'    .OR. &
                       readkey(k)%shortname == 'cb38'  .OR. &
                       readkey(k)%shortname == 'bvf'   .OR. &
                       readkey(k)%shortname == 'icei2' .OR. &
                       readkey(k)%shortname == 'ws'))

    IF ( do_plev ) EXIT

   ENDDO

 ENDIF

 CALL get_pid(maxkey,nreadkey,npppkey,readkey,glist(gid)%geo)

 !
 ! Turn off reading if output is GRIB and we have no translation
 ! and no postprocessing is done
 !

 IF (       npppkey == 0      .AND. &
      output_format == 'GRIB' .AND. &
       input_format == 'FA' ) THEN
   ! Copy the input to tmp array
   j=0
   DO i=1,nreadkey
     IF ( readkey(i)%pid /= -1 ) THEN
      j = j + 1
      tmpkey(j) = readkey(i)
     ELSE
      IF ( printlev > 1 ) WRITE(6,*)'Skip:',readkey(i)%faname
     ENDIF
   ENDDO

   nreadkey = j
   DO i=1,nreadkey
      readkey(i) = tmpkey(i)
   ENDDO

 ENDIF

 IF ( .NOT. lignore_duplicates ) CALL cross_check_readkey(nreadkey,readkey)

 IF (printlev > 0 ) WRITE(6,*)
 IF (printlev > 0 ) WRITE(6,*)'Done setup_readkey (nreadkey,npppkey)',&
                    nreadkey,npppkey
 IF (printlev > 0 ) WRITE(6,*)

 CALL grib_release(tid)

 lmakemean=llmakemean

 RETURN

END SUBROUTINE setup_readkey
