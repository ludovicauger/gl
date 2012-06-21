SUBROUTINE PNTERP (ILEV,NLEV,PP,POS)

!**** *PNTERP*

!       PURPOSE.
!      ----------

!           INTERPOLATE POSITION OF PRESSURE OR HEIGHT
!               WITHIN TABLE OF UPPER AIR LEVELS

!       INTERFACE.
!      ------------

!         CALL PNTERP (ILEV,NLEV,PP,POS)

!        INPUT
!         ILEV   -  TABLE OF STANDARD PRESSURE OR HEIGHT LEVELS
!         NLEV   -  DIMENSION OF ILEV
!         PP     -  PRESSURE LEVEL

!        OUTPUT
!         IERR   -  ERROR CODE
!         POS    -  INTERPOLATED POSITION WITHIN TABLE

!       METHOD.
!      ---------

!           IF VALUES OF ILEV INCREASE, HEIGHT ASSUMED, LINEAR IN Z
!           IF VALUES OF ILEV DECREASE, PRESSURE ASSUMED, LINEAR IN LOGP

!       EXTERNALS.
!      -----------

!         NONE

!       REFERENCE.
!      ------------

!         NONE

!       AUTHOR.
!      ---------

!         B. NORRIS,  ECMWF,  JANUARY 1989.

!       MODIFICATIONS.
!      ----------------

!         NONE


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PP, EPS, POS

!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: ILEV
INTEGER(KIND=JPIM) :: NLEV

DIMENSION ILEV(NLEV)
LOGICAL LDOWN
DATA EPS/0.000001_JPRB/

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IERR, JLEV, JPOS


!    -------------------------------------------------------------------

!                       1.  SETUP
!                     ------------

100 CONTINUE
IERR=0
LDOWN=.FALSE.
IF(ILEV(1) > ILEV(NLEV)) LDOWN=.TRUE.

!    -------------------------------------------------------------------

!           2.  CHECK WHETHER VALUE IS OUTSIDE TABLE LIMITS
!         --------------------------------------------------

200 CONTINUE
IF(LDOWN) THEN
  IF(PP >= REAL(ILEV(1))) THEN
    POS=1.0_JPRB+EPS
    GO TO 400
  ENDIF
  IF(PP <= REAL(ILEV(NLEV))) THEN
    POS=REAL(NLEV)-EPS
    GO TO 400
  ENDIF
ELSE
  IF(PP <= REAL(ILEV(1))) THEN
    POS=1.0_JPRB+EPS
    GO TO 400
  ENDIF
  IF(PP >= REAL(ILEV(NLEV))) THEN
    POS=REAL(NLEV)-EPS
    GO TO 400
  ENDIF
ENDIF

!    ------------------------------------------------------------------

!          3.   VALUE IS BETWEEN MAX AND MIN TABLE VALUES
!         ------------------------------------------------

300 CONTINUE

!         3.2   VALUE IS BETWEEN 2 TABLE VALUES

DO 322 JLEV=1,NLEV-1
  IF(LDOWN) THEN
    IF(PP <= REAL(ILEV(JLEV)).AND.PP >= REAL(ILEV(JLEV+1)))THEN
      JPOS=JLEV
      GO TO 324
    ENDIF
  ELSE
    IF(PP >= REAL(ILEV(JLEV)).AND.PP <= REAL(ILEV(JLEV+1)))THEN
      JPOS=JLEV
      GO TO 324
    ENDIF
  ENDIF
322 CONTINUE
324 CONTINUE

!           3.3   INTERPOLATE

IF(LDOWN) THEN
  POS=REAL(JPOS)+&
   &(LOG(REAL(ILEV(JPOS)))-LOG(PP))/&
   &(LOG(REAL(ILEV(JPOS)))-LOG(REAL(ILEV(JPOS+1))))
ELSE
  POS=REAL(JPOS)+&
   &(REAL(ILEV(JPOS))-PP)/&
   &(REAL(ILEV(JPOS))-REAL(ILEV(JPOS+1)))
ENDIF

!    ------------------------------------------------------------------

!                   4.   EXIT
!                  -----------

400 CONTINUE
RETURN
END SUBROUTINE PNTERP
