SUBROUTINE GNHPRE( &
 ! --- INPUT -------------------------------------------
 & KPROMA,KFLEV,KSTART,KEND,PSPD,PREF, &
 ! --- OUTPUT ------------------------------------------
 & PNHPREF,PNHPPI,PRNHPPI,PDEP &
 & )

#ifdef DOC
! GNHPRE - Computation of the total pressure "pre" on layers,
!          from the "pressure departure" prognostic variable.

! Purpose
! -------
!   Computes on model layers.
!    * the total pressure "pre".
!    * the pressure departure "pre - prehyd".
!    * the ratios pre/prehyd and prehyd/pre.

! Interface
! ---------
!   INPUT:
!    KPROMA  - horizontal dimension.
!    KFLEV   - number of levels.
!    KSTART  - start of work.
!    KEND    - end of work.
!    PSPD    - NH pressure departure prognostic variable.
!    PREF    - hydrostatic pressure "prehyd" on layers.

!   OUTPUT:
!    PNHPREF - total pressure "pre" on layers.
!    PNHPPI  - ratio pre/prehyd on layers.
!    PRNHPPI - ratio prehyd/pre on layers.
!    PDEP    - pressure departure "pre - prehyd" on layers.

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPREF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHPPI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRNHPPI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDEP(KPROMA,KFLEV) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPRE',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

IF ( NPDVAR == 2 ) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KEND
      PNHPPI(JROF,JLEV)=EXP(PSPD(JROF,JLEV))
      PRNHPPI(JROF,JLEV)=1.0_JPRB/PNHPPI(JROF,JLEV)
      PDEP(JROF,JLEV)=( PNHPPI(JROF,JLEV) - 1.0_JPRB )*PREF(JROF,JLEV)  
      PNHPREF(JROF,JLEV)=PDEP(JROF,JLEV)+PREF(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPRE',1,ZHOOK_HANDLE)

END SUBROUTINE GNHPRE

