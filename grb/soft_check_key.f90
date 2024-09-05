 SUBROUTINE soft_check_key(k,g,n,f)
    USE grib_api_list, ONLY: glist_maxkey,print_grib_api_key
    USE glkind, ONLY: jpim
    USE typez, ONLY : grib_api_key
    USE namelist_control, ONLY : printlev,lignore_duplicates,&
                                 output_format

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

    LOGICAL :: lmusc = .FALSE.
    !--------------------------------------------

    lheader = .TRUE.

    ! Special case for MUSC_FORCING
    IF (     TRIM(output_format) == 'MUSC_FORCING_FA'  ) THEN
     lmusc = .TRUE.
    ELSEIF ( TRIM(output_format) == 'MUSC_FORCING_LFI' ) THEN
     lmusc = .TRUE.
    ENDIF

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
          t%shortname /= '#'       ) THEN
      found = ( found .AND. t%shortname == g(i)%shortname )
      IF(found) c = 'Found shortName: '//t%shortname//' '
     ELSEIF ( t%faname /= '#' .AND. &
              (lmusc .OR. g(i)%faname /= '#' )) THEN
      found = ( found .AND. t%faname == g(i)%faname )
      IF(found) c = 'Found FANAME   : '//t%faname//' '
     ELSEIF ( t%pid /= -1 ) THEN
      found = ( found .AND.  t%pid  == g(i)%pid )
      IF(found) c = 'Found pid      : '//char(t%pid)//' '
     ELSE
      WRITE(6,*)'No method for recognition'
      CALL print_grib_api_key(' ->',t)
      CALL print_grib_api_key(' ->',g(i))
      CALL abort
     ENDIF

     IF ( .NOT. found ) cycle CHECK
     IF( printlev > 1 ) CALL print_grib_api_key(c,t)

     SELECT CASE(g(i)%gv)
       CASE(1)
         found = found .AND. is_equal(t%tri,g(i)%tri)
         found = found .AND. is_equal(t%t2v,g(i)%t2v)
       CASE(2)
         found = found .AND. is_equal(t%pdtn,g(i)%pdtn)
     END SELECT

     IF ( .NOT. found ) cycle CHECK

     found = found .AND. is_equal(t%endstep,g(i)%endstep)
     found = found .AND. is_equal(t%member,g(i)%member)
     found = found .AND. is_equal(t%date,g(i)%date)
     found = found .AND. is_equal(t%time,g(i)%time)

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

    CONTAINS
 
 !-------------------------------------------------------------
 !-------------------------------------------------------------
 !-------------------------------------------------------------

  LOGICAL FUNCTION is_equal(t,g)

   IMPLICIT NONE

   INTEGER(KIND=JPIM) :: t,g

   is_equal = ( t == g  .OR. &
                t == -1 .OR. &
                g == -1 )

  END FUNCTION is_equal

 END SUBROUTINE soft_check_key

