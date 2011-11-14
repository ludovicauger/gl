MODULE grib_api_list

 !
 ! Subroutines and variables for grib api handling
 !
 ! Ulf Andrae, SMHI, 2010
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,  ONLY: grib_api_key,grib_api_head

 IMPLICIT NONE

 ! GRIB_API search settings
 INTEGER, PARAMETER :: nie  = 8 ! Number of index entries
 INTEGER, PARAMETER :: clen = 100

 ! List of keys to index over
 CHARACTER(LEN=clen), PARAMETER :: &
 cin(nie) = (/'editionNumber',     &
              'dataDate     ',     &
              'dataTime     ',     &
              'startStep    ',     &
              'endStep      ',     &
              'typeOfLevel  ',     &
              'shortName    ',     &
              'level        '/)

 ! Type 
 ! 1 Integer
 ! 2 Character
 INTEGER, PARAMETER :: tin(nie)  = (/1,1,1,1,1,2,2,1/)


 SAVE

 INTEGER(KIND=jpim), PARAMETER :: maxfiles = 10

 INTEGER :: nhead = 0
 INTEGER :: glist_maxkey

 TYPE (grib_api_head), TARGET :: glist(maxfiles)

 LOGICAL :: lgribinfo    = .FALSE.
 LOGICAL :: lgribprint   = .TRUE.
 LOGICAL :: lmakemean    = .FALSE.
 LOGICAL :: do_set_ksec  = .TRUE.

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

 SUBROUTINE soft_check_key_name(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(IN   ) :: g(glist_maxkey)
    TYPE(grib_api_key), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i,nnn,nbit
    LOGICAL            :: found,lwrite
    CHARACTER(LEN=16)  :: cname

    !--------------------------------------------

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

    RETURN

 END SUBROUTINE soft_check_key_name
 !
 !------------------------------------------------
 !
 SUBROUTINE soft_check_key(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(IN   ) :: g(glist_maxkey)
    TYPE(grib_api_key), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i,nnn,nbit
    LOGICAL            :: found,lwrite
    CHARACTER(LEN=16)  :: cname

    !--------------------------------------------

    ! Set and store data
    k%pos  = -1
    nnn    = k%nnn
    cname  = TRIM(k%faname)
    lwrite = k%lwrite
    nbit   = k%nbit

    IF ( k%shortname == 'unknown' ) THEN

     CHECK_PID : DO i=1,n

      found = (                           &
      k%levtype   == g(i)%levtype  .AND.  &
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
