#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!OPTION! -O nochg
!OCL  NOUNROLL,NOPREEX,NOEVAL
SUBROUTINE SUHDF2(YDDIM)

!**** *SUHDF2*   - Initialize horizontal diffusion for 2D models (shallow-water, vorticity models)

!     Purpose.
!     --------

!         COMPUTES HORIZONTAL DIFFUSION COEFFICIENTS BY USE OF SHAPE FUNCTION

!**   Interface.
!     ----------
!        *CALL* *SUHDF2

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      K. Yessad (CNRM/GMAP) from SUHDF
!      Original : Jan 2012

!     Modifications.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDYN   , ONLY : YRDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM) :: JN
LOGICAL :: LLGRID
REAL(KIND=JPRB) :: ZEFOLD, ZEFOLV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

! * FUNCTIONS AND FUNCTION ARGUMENTS:
REAL(KIND=JPRB) :: PDISPE
REAL(KIND=JPRB) :: PDISPVOR
INTEGER(KIND=JPIM) :: KMAX, KN
REAL(KIND=JPRB) :: PEXPDH

! * HORIZONTAL DIFFUSION SHAPE FUNCTIONS:
PDISPE(KN,KMAX,PEXPDH)=( MAX ( 0.0_JPRB ,&
 & (SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB))-YRDYN%FRANDH)&
 & /(1.0_JPRB-YRDYN%FRANDH) ) )**PEXPDH  
PDISPVOR(KN,KMAX,PEXPDH)=( MAX ( 0.0_JPRB ,&
 & (SQRT(MAX(0.0_JPRB,REAL(KN*(KN+1)-MIN(REAL(KMAX,JPRB),2.0_JPRB),JPRB) &
 & /REAL(KMAX*(KMAX+1)-MIN(REAL(KMAX,JPRB),2.0_JPRB),JPRB))) &
 & -YRDYN%FRANDH)&
 & /(1.0_JPRB-YRDYN%FRANDH) ) )**PEXPDH  

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUHDF2',0,ZHOOK_HANDLE)
ASSOCIATE(NDLON=>YDDIM%NDLON, NSMAX=>YDDIM%NSMAX, &
 & FRANDH=>YRDYN%FRANDH, HDIRDIV=>YRDYN%HDIRDIV, HDIRSP=>YRDYN%HDIRSP, &
 & HDIRVOR=>YRDYN%HDIRVOR, LRDISPE_EC=>YRDYN%LRDISPE_EC, RDIDIV=>YRDYN%RDIDIV, &
 & RDISP=>YRDYN%RDISP, RDIVOR=>YRDYN%RDIVOR, REXPDH=>YRDYN%REXPDH)
!     ------------------------------------------------------------------

!*       1.    MAIN HORIZONTAL DIFFUSION.
!              --------------------------

LLGRID=NSMAX > (NDLON+3)/3
WRITE(NULOUT,*) ' SUHDF2, LLGRID=',LLGRID,' NSMAX=',NSMAX,' NDLON=',NDLON

!*       1.1   Computation of RDI[X] for ECMWF type set-up:

IF (LRDISPE_EC) THEN

  WAVE_LOOP_EC : DO JN=0,NSMAX
    IF(HDIRVOR > 1.0_JPRB) THEN
      RDIVOR(1,JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRVOR
    ELSE
      RDIVOR(1,JN)=0.0_JPRB
    ENDIF
    IF(HDIRDIV > 1.0_JPRB) THEN
      RDIDIV(1,JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRDIV
    ELSE
      RDIDIV(1,JN)=0.0_JPRB
    ENDIF
    IF (HDIRSP > 1.0_JPRB) THEN
      RDISP(JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRSP
    ELSE
      RDISP(JN)=0.0_JPRB
    ENDIF
  ENDDO WAVE_LOOP_EC

ENDIF ! LRDISPE_EC

!*       1.2   Computation of RDI[X] for METEO-FRANCE type set-up:

IF (.NOT.LRDISPE_EC) THEN

  WAVE_LOOP_MF : DO JN=0,NSMAX
    IF(HDIRVOR > 1.0_JPRB) THEN
      RDIVOR(1,JN)=PDISPVOR(JN,NSMAX,REXPDH)/HDIRVOR
    ELSE
      RDIVOR(1,JN)=0.0_JPRB
    ENDIF
    IF(HDIRDIV > 1.0_JPRB) THEN
      RDIDIV(1,JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRDIV
    ELSE
      RDIDIV(1,JN)=0.0_JPRB
    ENDIF
    IF (HDIRSP > 1.0_JPRB) THEN
      RDISP(JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRSP
    ELSE
      RDISP(JN)=0.0_JPRB
    ENDIF
  ENDDO WAVE_LOOP_MF

ENDIF ! .NOT.LRDISPE_EC

!*       1.3   Diagnostic of e-folding time:

IF(RDIVOR(1,NSMAX) > 1E-7_JPRB) THEN
  ZEFOLV=1.0_JPRB/RDIVOR(1,NSMAX)/3600._JPRB
ELSE
  ZEFOLV=0._JPRB
ENDIF
IF(RDIDIV(1,NSMAX) > 1E-7_JPRB) THEN
  ZEFOLD=1.0_JPRB/RDIDIV(1,NSMAX)/3600._JPRB
ELSE
  ZEFOLD=0._JPRB
ENDIF
WRITE(NULOUT,*) '  E-FOLDING TIME FOR VORTICITY=',ZEFOLV,' AND FOR DIVERGENCE=',ZEFOLD,' HOURS '

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUHDF2',1,ZHOOK_HANDLE)
END SUBROUTINE SUHDF2
