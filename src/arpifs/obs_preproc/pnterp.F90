SUBROUTINE PNTERP (KLEVLIST,KLEV,PLP,POSI,CDPUNIT)

!**** *PNTERP*

!       PURPOSE.
!      ----------

!           INTERPOLATE POSITION OF PRESSURE OR HEIGHT
!               WITHIN TABLE OF UPPER AIR LEVELS

!       INTERFACE.
!      ------------

!         CALL PNTERP (KLEVLIST,KLEV,PLP,POSI,CDPUNIT)

!        INPUT
!         KLEVLIST   - TABLE OF STANDARD PRESSURE OR HEIGHT LEVELS
!         KLEV       - DIMENSION OF KLEVLIST
!         PLP         - PRESSURE LEVEL
!         CDPUNIT    - PRESSURE UNIT

!        OUTPUT
!         POSI       - INTERPOLATED POSITION WITHIN TABLE

!       METHOD.
!      ---------

!           IF VALUES OF KLEVLIST INCREASE, HEIGHT ASSUMED, LINEAR IN Z
!           IF VALUES OF KLEVLIST DECREASE, PRESSURE ASSUMED, LINEAR IN LOGP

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad (Aug 2009): rename some variables
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVLIST(KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLP 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POSI
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPUNIT 

!    -------------------------------------------------------------------

REAL(KIND=JPRB) :: Z_EPS, ZP, ZPUNIT

INTEGER(KIND=JPIM) :: ILEV(KLEV)
LOGICAL :: LLDOWN
DATA Z_EPS/0.000001_JPRB/

INTEGER(KIND=JPIM) :: JLEV, JJPOS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PNTERP',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

!                       1.  SETUP
!                           -----

100 CONTINUE

!         1.0   PRESSURE unit

ZPUNIT  = 1.0_JPRB
IF(CDPUNIT == 'Pa') ZPUNIT = 100.0_JPRB

!         1.1   CHECK IF LEVEL VALUSE INCREASE/DECREASE

LLDOWN=.FALSE.
IF(KLEVLIST(1) > KLEVLIST(KLEV)) LLDOWN=.TRUE.

!         1.1.1 PRESSURE LEVELS

ZP      = PLP          / ZPUNIT
ILEV(:) = KLEVLIST(:) / ZPUNIT


!    -------------------------------------------------------------------

!           2.  CHECK WHETHER VALUE IS OUTSIDE TABLE LIMITS
!               -------------------------------------------

200 CONTINUE
IF(LLDOWN) THEN
  IF(ZP >= REAL(ILEV(1))) THEN
    POSI=1.0_JPRB+Z_EPS
    GO TO 400
  ENDIF
  IF(ZP <= REAL(ILEV(KLEV))) THEN
    POSI=REAL(KLEV)-Z_EPS
    GO TO 400
  ENDIF
ELSE
  IF(ZP <= REAL(ILEV(1))) THEN
    POSI=1.0_JPRB+Z_EPS
    GO TO 400
  ENDIF
  IF(ZP >= REAL(ILEV(KLEV))) THEN
    POSI=REAL(KLEV)-Z_EPS
    GO TO 400
  ENDIF
ENDIF

!    ------------------------------------------------------------------

!          3.   VALUE IS BETWEEN MAX AND MIN TABLE VALUES
!               -----------------------------------------

300 CONTINUE

!         3.2   VALUE IS BETWEEN 2 TABLE VALUES

DO JLEV=1,KLEV-1
  IF(LLDOWN) THEN
    IF(ZP <= REAL(ILEV(JLEV)).AND.ZP >= REAL(ILEV(JLEV+1)))THEN
      JJPOS=JLEV
      GO TO 324
    ENDIF
  ELSE
    IF(ZP >= REAL(ILEV(JLEV)).AND.ZP <= REAL(ILEV(JLEV+1)))THEN
      JJPOS=JLEV
      GO TO 324
    ENDIF
  ENDIF
ENDDO
324 CONTINUE

!           3.3   INTERPOLATE

IF(LLDOWN) THEN
  POSI=REAL(JJPOS)+&
   & (LOG(REAL(ILEV(JJPOS)))-LOG(ZP))/&
   & (LOG(REAL(ILEV(JJPOS)))-LOG(REAL(ILEV(JJPOS+1))))  
ELSE
  POSI=REAL(JJPOS)+&
   & (REAL(ILEV(JJPOS))-ZP)/&
   & (REAL(ILEV(JJPOS))-REAL(ILEV(JJPOS+1)))  
ENDIF

!    ------------------------------------------------------------------

!                   4.   EXIT
!                        ----

400 CONTINUE
!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PNTERP',1,ZHOOK_HANDLE)
END SUBROUTINE PNTERP
