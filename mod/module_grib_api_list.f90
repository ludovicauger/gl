MODULE grib_api_list

 !
 ! Subroutines and variables for grib api handling
 !
 ! Ulf Andrae, SMHI, 2010-2018
 !

 USE glkind,           ONLY : jpim
 USE typez,            ONLY : grib_api_head

 IMPLICIT NONE

 SAVE

 INTEGER(KIND=jpim), PARAMETER :: maxfiles = 10

 INTEGER :: nhead = 0        ! Number of glist headers allocated
 INTEGER :: nhead_allocs = 0 ! Counter of number of glist headers allocated since start of program (for ordering)
 INTEGER :: memid = -1       ! Handle index for the memory storage
 INTEGER :: glist_maxkey

 TYPE (grib_api_head), TARGET :: glist(maxfiles)

 LOGICAL :: lgribinfo    = .FALSE.
 LOGICAL :: lgribprint   = .TRUE.
 LOGICAL :: lmakemean    = .FALSE.
 LOGICAL :: do_set_ksec  = .TRUE.
 LOGICAL :: fake_write = .FALSE.

 ! Table 4 conventions and conversion units

 INTEGER(KIND=jpim) :: &
 unit_of_time(0:15) = (/ 1,60,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,15,30,-1/)

 INTERFACE init_grib_api_key
   MODULE PROCEDURE init_ga_key
   MODULE PROCEDURE init_ga_keys
 END INTERFACE init_grib_api_key

 ! Keep external for reduced inter-module-deps
 INTERFACE print_grib_api_key
 SUBROUTINE print_grib_api_key(prefix,key,lheader)
  USE typez, ONLY : grib_api_key
  IMPLICIT NONE
  CHARACTER(LEN=*),   INTENT(IN) :: prefix
  TYPE(grib_api_key), INTENT(IN) :: key
  LOGICAL, OPTIONAL,  INTENT(IN) :: lheader
 END SUBROUTINE print_grib_api_key
 END INTERFACE print_grib_api_key

 CONTAINS

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE clear_grib_api_head(g,i)
    USE glkind, ONLY: jpim,jprb
    USE typez, ONLY : grib_api_key

    IMPLICIT NONE

    ! Input
    TYPE(grib_api_head), INTENT(INOUT) :: g
    INTEGER(KIND=jpim), OPTIONAL :: i

    ! Local
    INTEGER(KIND=jpim) :: j

    !--------------------------------------------------------

    IF (g%allocated) DEALLOCATE(g%key) ; NULLIFY(g%key)
    IF (ASSOCIATED(g%ahalf)) DEALLOCATE(g%ahalf) ; NULLIFY(g%ahalf)
    IF (ASSOCIATED(g%bhalf)) DEALLOCATE(g%bhalf) ; NULLIFY(g%bhalf)
    IF (ASSOCIATED(g%afull)) DEALLOCATE(g%afull) ; NULLIFY(g%afull)
    IF (ASSOCIATED(g%bfull)) DEALLOCATE(g%bfull) ; NULLIFY(g%bfull)

    g%nkey       = 0
    g%iseq       = 0
    g%allocated  = .FALSE.
    g%geo%do_geo = .TRUE.
    g%get_vlev   = .TRUE.

    g%geo%nlev = 0
    g%geo%lonc = 999._jprb
    g%geo%latc = 999._jprb

    g%framework = 'GL'

    ! Clear the memory data storage
    IF ( ASSOCIATED(g%fld) ) THEN
     DEALLOCATE(g%fld)
     NULLIFY(g%fld)
    ENDIF

    IF ( ASSOCIATED(g%fl) ) THEN
     DO j=1,g%nl
      IF ( ASSOCIATED(g%fl(j)%fld) ) THEN
       DEALLOCATE(g%fl(j)%fld)
       NULLIFY(g%fl(j)%fld)
      ENDIF
     ENDDO
     DEALLOCATE(g%fl,g%kl)
     NULLIFY(g%fl,g%kl)
     g%nl = 0
     g%ml = 0
    ENDIF
    
    ! point nhead to last allocated header
    nhead = MAXLOC(glist(:)%iseq,DIM=1)
    
    IF ( PRESENT(i) ) THEN
     i = -1
    ENDIF

    RETURN

 END SUBROUTINE clear_grib_api_head

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE soft_check_key_name(k,g,n,f)
    USE glkind, ONLY: jpim
    USE typez, ONLY : grib_api_key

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
    USE glkind, ONLY: jpim
    USE typez, ONLY : grib_api_key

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
     t%levtype   == g(i)%levtype  .AND.  &
     t%level     == g(i)%level    )

     IF ( t%shortname /= 'unknown' .AND. &
          t%shortname /= '#' ) THEN
      found = ( found .AND.                &
      t%shortname == g(i)%shortname )
     ELSEIF ( t%pid /= -1 ) THEN
      found = ( found .AND.                &
      t%pid  == g(i)%pid )
     ELSEIF ( t%faname /= '#' ) THEN
      found = ( found .AND.                &
      t%faname == g(i)%faname )
     ELSE
      WRITE(6,*)'No method for recognition'
      CALL print_grib_api_key(' ->',t)
      CALL abort
     ENDIF

     SELECT CASE(g(i)%gv)
       CASE(1)
         found = ( found .AND.                &
         (t%tri       == g(i)%tri      .OR.   &
          t%tri       == -1            .OR.   &
             -1       == g(i)%tri ) )
       CASE(2)
         found = ( found .AND.                &
         (t%pdtn      == g(i)%pdtn     .OR.   &
          t%pdtn      == -1            .OR.   &
              -1      == g(i)%pdtn ) )
     END SELECT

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
             WRITE(6,*)'Ambiguous fields, ',k%pos,'/',i,' have you specified enough keys?'
             WRITE(6,*)' Asking for:'
             CALL print_grib_api_key('  ->',t,.FALSE.)
             WRITE(6,*)' Found:'
             CALL print_grib_api_key('  ->',g(k%pos))
             lheader = .FALSE.
           ENDIF
           CALL print_grib_api_key('  ->',g(i))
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
     CALL flush(6)
     CALL abort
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
    USE glkind, ONLY: jpim
    USE typez, ONLY : grib_api_key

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

#ifdef ECCODES_VERSION
 SUBROUTINE init_ga_key_plc()
 ! eccodes versions >= 2.20.0
 ! inverts the logic of preferLocalConcepts when encoding
 ! Set invert_prefer_local_version_low and _high to bracket the faulty versions.
 ! https://jira.ecmwf.int/browse/SUP-3363 refers.

    USE glkind,  ONLY: jprb
    USE konstants,        ONLY: preferLC,preferLCW, &
                                invert_prefer_local_version_low, &
                                invert_prefer_local_version_high
    USE eccodes, ONLY: codes_get_api_version

    IMPLICIT NONE
    INTEGER(KIND=jpim) :: iret,api_version=0

 !--------------------------------------------------

   if ( preferLC < 0 .OR. preferLCW < 0 ) THEN
    preferLC  = 1
    preferLCW = preferLC

    CALL codes_get_api_version(api_version,iret)

    IF ( &
     invert_prefer_local_version_low <= api_version .and. &
     api_version <= invert_prefer_local_version_high) THEN
      write(*,*)'Using eccodes version: ',api_version
      write(*,*)'Setting "preferLocalConcepts" to 0'
      preferLCW = 0
    ENDIF
   ENDIF

 END SUBROUTINE init_ga_key_plc
#endif

 !
 !------------------------------------------------
 !

 SUBROUTINE init_ga_key(key)
    USE glkind, ONLY: jprb
    USE typez, ONLY : grib_api_key

    IMPLICIT NONE

    TYPE(grib_api_key), INTENT(INOUT) :: key

 !--------------------------------------------------

    key =  grib_api_key('#','#','#','#','#', &
                        '#','#',             &
                        -1, 1,-1,-1,-1,      &
                        -1,-1,-1,-1,-1,      &
                        -1,-1,-1,-1, 0,      &
                        -1,-1, 0,-1, 0,-1,   &
                        0._jprb,0._jprb,     &
                        0._jprb,0._jprb,     &
                        .TRUE.,.FALSE.)

#ifdef ECCODES_VERSION
   CALL init_ga_key_plc()
#endif

 END SUBROUTINE init_ga_key

 !
 !------------------------------------------------
 !

SUBROUTINE init_ga_keys(n,key)
    USE glkind, ONLY: jpim
    USE typez, ONLY : grib_api_key

    IMPLICIT NONE

    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(INOUT) :: key(n)

    INTEGER :: i

 !--------------------------------------------------

    DO i=1,n
        CALL init_ga_key(key(i))
    ENDDO

END SUBROUTINE init_ga_keys

 !
 !------------------------------------------------
 !

 SUBROUTINE print_allkeys(n,key)
    USE glkind, ONLY : jpim
    USE typez, ONLY : grib_api_key

    IMPLICIT NONE

    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(INOUT) :: key(n)

    INTEGER :: k

 !-------------------------------------------------------------

    DO k=1,n
        CALL print_grib_api_key('',key(k))
    ENDDO

    WRITE(6,*)

 END SUBROUTINE print_allkeys

 !
 !------------------------------------------------
 !

END MODULE grib_api_list
