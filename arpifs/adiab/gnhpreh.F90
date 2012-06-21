SUBROUTINE GNHPREH( &
 ! --- INPUT -------------------------------------------
 & KPROMA,KFLEV,KSTART,KEND,PSPD,PREH, &
 ! --- OUTPUT ------------------------------------------
 & PNHPREH,PDELNHPRE &
 & )

#ifdef DOC
! GNHPREH - Computation of the total pressure "pre" on half levels,
!           from the "pressure departure" prognostic variable.

! Purpose
! -------
!   Computes:
!    * the total pressure "pre" on half levels.
!    * the total pressure depth "Delta pre" on full levels.
!   The assumptions currently done are:
!    1/ The pressure departure prognostic variable at the half levels
!       is the average of those at the full levels.
!    2/ The pressure departure "pre - prehyd" is zero at the top of the model.

! Interface
! ---------
!   INPUT:
!    KPROMA    - horizontal dimension.
!    KFLEV     - number of levels.
!    KSTART    - start of work.
!    KEND      - end of work.
!    PSPD      - NH pressure departure prognostic variable on full levels.
!    PREH      - hydrostatic pressure "prehyd" on half levels.

!   OUTPUT:
!    PNHPREH   - total pressure "pre" on half levels.
!    PDELNHPRE - total pressure depth "Delta pre" on full levels.

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   K. YESSAD (MF/CNRM/GMAP), Dec 2004.

! Modifications
! -------------
!------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMDYNA  , ONLY : NPDVAR
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPREH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDELNHPRE(KPROMA,KFLEV) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZSPDH
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPREH',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

! * Computation of total pressure "pre" on half levels:

IF ( NPDVAR == 2 ) THEN

  ! * Top (the pressure departure "pre - prehyd" is assumed to be zero):
  PNHPREH(KSTART:KEND,0)=PREH(KSTART:KEND,0)

  ! * Half layers 1 to KFLEV-1:
  DO JLEV=1,KFLEV-1
    DO JROF=KSTART,KEND
      ZSPDH=0.5_JPRB*(PSPD(JROF,JLEV)+PSPD(JROF,JLEV+1))
      PNHPREH(JROF,JLEV)=EXP(ZSPDH)*PREH(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Surface:
  !   The pressure departure variable is assumed to be constant
  !   under the full level l=nflevg.
  DO JROF=KSTART,KEND
    ZSPDH=PSPD(JROF,KFLEV)
    PNHPREH(JROF,KFLEV)=EXP(ZSPDH)*PREH(JROF,KFLEV)
  ENDDO

ENDIF

! * Computation of the total pressure depth "Delta pre" on full layers.

DO JLEV=1,KFLEV
  DO JROF=KSTART,KEND
    PDELNHPRE(JROF,JLEV)=PNHPREH(JROF,JLEV)-PNHPREH(JROF,JLEV-1)
  ENDDO
ENDDO

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPREH',1,ZHOOK_HANDLE)

END SUBROUTINE GNHPREH

