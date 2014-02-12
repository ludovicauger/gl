MODULE grib_api_list

 !
 ! Subroutines and variables for grib api handling
 !
 ! Ulf Andrae, SMHI, 2010
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,  ONLY: grib_api_key,grib_api_head

 IMPLICIT NONE

 SAVE

 INTEGER(KIND=jpim), PARAMETER :: maxfiles = 10

 INTEGER :: nhead = 0      ! Number of glist headers allocated
 INTEGER :: memid = -1     ! Handle index for the memory storage
 INTEGER :: glist_maxkey

 TYPE (grib_api_head), TARGET :: glist(maxfiles)

 LOGICAL :: lgribinfo    = .FALSE.
 LOGICAL :: lgribprint   = .TRUE.
 LOGICAL :: lmakemean    = .FALSE.
 LOGICAL :: do_set_ksec  = .TRUE.

 ! Table 4 conventions and conversion units

 INTEGER(KIND=jpim) :: &
 unit_of_time(0:15) = (/ 1,60,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,15,30,-1/)

 CONTAINS

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE clear_grib_api_head(g)

    IMPLICIT NONE

    TYPE(grib_api_head), INTENT(INOUT) :: g

    IF (g%allocated) DEALLOCATE(g%key)
    IF (ASSOCIATED(g%ahalf)) DEALLOCATE(g%ahalf)
    IF (ASSOCIATED(g%bhalf)) DEALLOCATE(g%bhalf)
    IF (ASSOCIATED(g%afull)) DEALLOCATE(g%afull)
    IF (ASSOCIATED(g%bfull)) DEALLOCATE(g%bfull)

    g%nkey       = 0
    g%allocated  = .FALSE.
    g%geo%do_geo = .TRUE.
    g%get_vlev   = .TRUE.

    g%geo%nlev = 0
    g%geo%lonc = 999._jprb
    g%geo%latc = 999._jprb

    RETURN

 END SUBROUTINE clear_grib_api_head

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE soft_check_key_name(k,g,n,f)

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(IN   ) :: g(glist_maxkey)
    TYPE(grib_api_key), INTENT(INOUT) :: k
    LOGICAL, OPTIONAL,  INTENT(IN)    :: f

    ! Local
    INTEGER(KIND=jpim) :: i,nnn,nbit
    LOGICAL            :: found,lwrite,lf
    CHARACTER(LEN=16)  :: cname
    CHARACTER(LEN=30)  :: c

    !--------------------------------------------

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

    CHECK : DO i=1,n

      found = ( TRIM(k%faname) == TRIM(g(i)%faname) )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i
         k%nbit   = nbit

         EXIT CHECK

      ENDIF

    ENDDO CHECK

    IF ( lf .AND. k%pos == -1 ) THEN
     c='Not Found '//TRIM(k%faname)//' '
     CALL print_grib_api_key(c,k)
     CALL abort
    ENDIF

    RETURN

 END SUBROUTINE soft_check_key_name
 !
 !------------------------------------------------
 !
 SUBROUTINE soft_check_key(k,g,n,f)

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(IN   ) :: g(glist_maxkey)
    TYPE(grib_api_key), INTENT(INOUT) :: k
    LOGICAL, OPTIONAL,  INTENT(IN)    :: f

    ! Local
    INTEGER(KIND=jpim) :: i,nnn,nbit
    LOGICAL            :: found,lwrite,lf
    CHARACTER(LEN=16)  :: cname

    !--------------------------------------------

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

    IF ( k%shortname == 'unknown' .OR. &
         k%shortname == '#' ) THEN

     CHECK_PID : DO i=1,n

      found = (                           &
      k%levtype   == g(i)%levtype  .AND.  &
      k%tri       == g(i)%tri      .AND.  &
      k%pid       == g(i)%pid      .AND.  &
      k%level     == g(i)%level )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i
         k%faname = TRIM(cname)
         k%nbit   = nbit

         EXIT CHECK_PID

      ENDIF

     ENDDO CHECK_PID

    ELSE

     CHECK_NAME : DO i=1,n

      found = (                            &
      k%levtype   == g(i)%levtype   .AND.  &
      k%tri       == g(i)%tri       .AND.  &
      k%shortname == g(i)%shortname .AND.  &
      k%level     == g(i)%level )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i
         k%faname = TRIM(cname)
         k%nbit   = nbit

         EXIT CHECK_NAME

      ENDIF

     ENDDO CHECK_NAME

    ENDIF

    IF ( lf .AND. k%pos == -1 ) THEN
      CALL print_grib_api_key('Not found:',k)
      CALL abort
    ENDIF

    RETURN

 END SUBROUTINE soft_check_key

 !
 !------------------------------------------------
 !

 SUBROUTINE full_check_key(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(IN   ) :: g(glist_maxkey)
    TYPE(grib_api_key), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i,nnn
    LOGICAL :: found,lwrite

    !--------------------------------------------

    ! Set and store data
    k%pos  = -1
    nnn    = k%nnn
    lwrite = k%lwrite

    CHECK : DO i=1,n

       found = (                &
       k%t2v == g(i)%t2v .AND.  &
       k%levtype == g(i)%levtype .AND.  &
       k%shortname == g(i)%shortname .AND.  &
       k%level == g(i)%level .AND.  &
       k%date  == g(i)%date  .AND.  &
       k%time  == g(i)%time  .AND.  &
       k%endstep  == g(i)%endstep  .AND.  &
       k%startstep  == g(i)%startstep )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i

         EXIT CHECK

      ENDIF

    ENDDO CHECK

    RETURN

 END SUBROUTINE full_check_key

 !
 !------------------------------------------------
 !

END MODULE grib_api_list
