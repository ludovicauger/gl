SUBROUTINE GNHPRE(&
 ! --- INPUT -------------------------------------------
 & YDGEOMETRY, KPROMA,KFLEV,KSTART,KEND,PSPD,PREF,&
 ! --- OUTPUT ------------------------------------------
 & PNHPREF,PNHPPI,PRNHPPI,PDEP)

! GNHPRE - Computation of the total pressure "pre" at full levels,
!          from the 'PD' prognostic variable.

! Purpose
! -------
!   Computes at model full levels.
!    * the total pressure "pre".
!    * the pressure departure "pre - prehyd".
!    * the ratios pre/prehyd and prehyd/pre.
!   The vertical derivative is applied to the NH departure of Phi.

! Interface
! ---------
!   INPUT:
!    KPROMA  - horizontal dimension.
!    KFLEV   - number of levels.
!    KSTART  - start of work.
!    KEND    - end of work.
!    PSPD    - NH pressure departure prognostic variable.
!    PREF    - hydrostatic pressure "prehyd" at full levels.

!   OUTPUT:
!    PNHPREF - total pressure "pre" at full levels.
!    PNHPPI  - ratio pre/prehyd at full levels.
!    PRNHPPI - ratio prehyd/pre at full levels.
!    PDEP    - pressure departure "pre - prehyd" at full levels.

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
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (Dec 2016): Prune obsolete options.
!------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYNA  , ONLY : NPDVAR, LRWSDLR, RC_PD1

! -----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),    INTENT(IN)        :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)        :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)        :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)        :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)        :: KEND 
REAL(KIND=JPRB),INTENT(IN)           :: PSPD(KPROMA,KFLEV) 
REAL(KIND=JPRB),INTENT(IN)           :: PREF(KPROMA,KFLEV) 
REAL(KIND=JPRB),INTENT(OUT)          :: PNHPREF(KPROMA,KFLEV) 
REAL(KIND=JPRB),INTENT(OUT)          :: PNHPPI(KPROMA,KFLEV) 
REAL(KIND=JPRB),INTENT(OUT)          :: PRNHPPI(KPROMA,KFLEV) 
REAL(KIND=JPRB),INTENT(OUT)          :: PDEP(KPROMA,KFLEV) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPRE',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

IF ( NPDVAR == 2 ) THEN

  DO JLEV=1,KFLEV
    IF (LRWSDLR) THEN
      DO JROF=KSTART,KEND
        PNHPPI(JROF,JLEV)=EXP(PSPD(JROF,JLEV)-RC_PD1*YDGEOMETRY%YRSTADLR%RCORPDF(JLEV))
      ENDDO
    ELSE
      DO JROF=KSTART,KEND
        PNHPPI(JROF,JLEV)=EXP(PSPD(JROF,JLEV))
      ENDDO
    ENDIF
    DO JROF=KSTART,KEND
      PRNHPPI(JROF,JLEV)=1.0_JPRB/PNHPPI(JROF,JLEV)
      PDEP(JROF,JLEV)=( PNHPPI(JROF,JLEV) - 1.0_JPRB )*PREF(JROF,JLEV)  
      PNHPREF(JROF,JLEV)=PDEP(JROF,JLEV)+PREF(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPRE',1,ZHOOK_HANDLE)

END SUBROUTINE GNHPRE

