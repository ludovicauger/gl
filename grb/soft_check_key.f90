 SUBROUTINE soft_check_key(k,g,n,f)
    USE grib_api_list, ONLY: glist_maxkey,print_grib_api_key
    USE glkind, ONLY: jpim
    USE typez, ONLY : grib_api_key
    USE namelist_control, ONLY : printlev,lignore_duplicates

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(IN   ) :: g(glist_maxkey)
    TYPE(grib_api_key), INTENT(INOUT) :: k
    LOGICAL, OPTIONAL,  INTENT(IN)    :: f

    ! Local
    INTEGER(KIND=jpim) :: i,j,nnn,nbit
    LOGICAL            :: found,lwrite,lf,lheader
    CHARACTER(LEN=16)  :: cname
    CHARACTER(LEN=30)  :: c
    TYPE(grib_api_key) :: t

    !--------------------------------------------

    lheader = .TRUE.

    IF ( PRESENT(f) ) THEN
     lf = f
    ELSE
     lf = .FALSE.
    ENDIF

    ! Set and store data
    k%pos  = -1
    nnn    = k%nnn
    cname  = TRIM(k%faname)
    lwrite = k%lwrite
    nbit   = k%nbit

    j = 0
    t = k
    CHECK : DO i=1,n

     found = (                           &
     t%levtype   /= '#'           .AND.  &
     t%level     /= -1            .AND.  &
     t%levtype   == g(i)%levtype  .AND.  &
     t%level     == g(i)%level    )

     IF ( t%shortname /= 'unknown' .AND. &
              t%shortname /= '#' ) THEN
      found = ( found .AND.                &
      t%shortname == g(i)%shortname )
      if(found) c = 'Found shortName: '//t%shortname//' '
     ELSEIF ( t%faname /= '#' ) THEN
      found = (                            &
      t%faname == g(i)%faname )
      if(found) c = 'Found FANAME   : '//t%faname//' '
     ELSEIF ( t%pid /= -1 ) THEN
      found = ( found .AND.                &
      t%pid  == g(i)%pid )
      if(found) c = 'Found pid      : '//char(t%pid)//' '
     ELSE
      WRITE(6,*)'No method for recognition'
      CALL print_grib_api_key(' ->',t)
      CALL abort
     ENDIF
     if(found .AND. printlev > 1 ) &
      CALL print_grib_api_key(c,t)

     IF ( .NOT. found ) cycle CHECK

     SELECT CASE(g(i)%gv)
       CASE(1)
         found = ( found .AND.                &
         (t%tri       == g(i)%tri      .OR.   &
          t%tri       == -1            .OR.   &
             -1       == g(i)%tri ) )
         found = ( found .AND.                &
         (t%t2v       == g(i)%t2v      .OR.   &
          t%t2v       == -1            .OR.   &
             -1       == g(i)%t2v ) )
       CASE(2)
         found = ( found .AND.                &
         (t%pdtn      == g(i)%pdtn     .OR.   &
          t%pdtn      == -1            .OR.   &
              -1      == g(i)%pdtn ) )
     END SELECT

     IF ( .NOT. found ) cycle CHECK

     found = ( found .AND.                &
      (t%endstep    == g(i)%endstep  .OR.   &
       t%endstep    == -1            .OR.   &
           -1      == g(i)%endstep ) )

     found = ( found .AND.                &
      (t%member    == g(i)%member   .OR.   &
       t%member    == -1            .OR.   &
           -1      == g(i)%member ) )

     found = ( found .AND.                &
      (t%date      == g(i)%date     .OR.   &
       t%date      == -1            .OR.   &
           -1      == g(i)%date   ) )

     found = ( found .AND.                &
      (t%time      == g(i)%time     .OR.   &
       t%time      == -1            .OR.   &
           -1      == g(i)%time   ) )

     IF ( found ) THEN 

         IF ( j /= 0 ) THEN
           IF ( lheader ) THEN
             WRITE(6,*)'Ambiguous fields(',j,') ',k%pos,'/',i,' have you specified enough keys?'
             WRITE(6,*)' Asking for:'
             CALL print_grib_api_key('  ->',t,.FALSE.)
             WRITE(6,*)' Found:'
             CALL print_grib_api_key('  ->'//g(k%pos)%faname//' ',g(k%pos))
             lheader = .FALSE.
           ENDIF
           CALL print_grib_api_key('  -> '//g(i)%faname//' ',g(i))
         ENDIF

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i
         k%faname = TRIM(cname)
         k%nbit   = nbit

         j = j + 1

         IF ( t%tri  /= -1 .AND. &
              t%pdtn /= -1 ) EXIT CHECK

     ENDIF

    ENDDO CHECK

    IF ( j > 1 ) THEN
     IF (printlev > 1 ) WRITE(6,*)'Abort because j = ',j,' unless lignore_duplicates (',lignore_duplicates,')'
     CALL flush(6)
     if ( .NOT. lignore_duplicates ) &
       CALL abort
    ENDIF

    IF ( lf .AND. k%pos == -1 ) THEN
      CALL print_grib_api_key('Not found:',k)
      CALL abort
    ENDIF

    RETURN

 END SUBROUTINE soft_check_key

