SUBROUTINE ECOPTRA(YDDIMV,YDRIP,CDCONF,YDSP)

!**** *ECOPTRA*  - copies the trajectory of the model
!                     the mean for ALADIN
!     Purpose.
!     --------
!     Copy the trajectory

!**   Interface.
!     ----------
!        *CALL* *ECOPTRA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      The additional state variables (the means
!                                 of u and v) of the ALADIN model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!      ALADIN internal documentation around TL and AD

!     Author.
!     -------
!      Andras Horanyi CNRM/GMAP/EXT (based on COPTRA)
!      Original : 95-07-19

!     Modifications.
!     --------------
!      Modified : 01-11-22 A.Bogatchev - fixed bug in calling from CNT3
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      G. Desroziers: 02-09-16 call ABORT if CDCONF = T
!      C. Fischer   : 03-09-30 Phase to CY27 and correct wrong phasing
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A. Bogatchev : 06-02-20 SP7A1 now in YOMSPJB
!      A. Bogatchev : 13-04-11 phasing cy40, coherence with mofifed modules
!                              and renamed namelists and functions
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
   
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : TRIP
USE YOMSPT7  , ONLY : SPA1T7
USE YOMVAR   , ONLY : LTRREF
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TRIP)  ,INTENT(INOUT) :: YDRIP
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
TYPE(SPECTRAL_FIELD), INTENT(IN)  :: YDSP

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JVAR ,ISTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOPTRA',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NFLEVG=>YDDIMV%NFLEVG, NSTART=>YDRIP%NSTART)
!     ------------------------------------------------------------------

IF(NSTEP==-999) THEN
  ISTEP=NSTART
ELSE
  ISTEP=NSTEP
ENDIF

!    ------------------------------------------------------------------

IF(LTRREF)THEN

!*     3.    WRITE Reference (needed for Jb) IN CORE.
!        ----------------------------------------

  IF(CDCONF == 'T')THEN
    DO JVAR=1,2
      DO JLEV=1,NFLEVG
        SPA1T7(JLEV,JVAR,ISTEP)=YDSP%SP1D(JLEV,JVAR)
      ENDDO
    ENDDO

!    ------------------------------------------------------------------

!*     4.    Read Reference (needed for Jb) IN CORE.
!        ----------------------------------------

  ELSEIF(CDCONF == 'B')THEN
  CALL ABOR1('CODE IS BROKEN BECAUSE SPA7 NO LONGER EXISTS 1')
  !  DO JVAR=1,2
  !    DO JLEV=1,NFLEVG
  !      SPA7%SP1D(JLEV,JVAR)=SPA1T7(JLEV,JVAR,ISTEP)
  !    ENDDO
  !  ENDDO

  ENDIF

!    ------------------------------------------------------------------

ELSE

  IF(CDCONF == 'B')THEN
    CALL ABOR1('ECOPTRA called with conf=B and LTRREF=F')
  ENDIF

ENDIF

!    ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECOPTRA',1,ZHOOK_HANDLE)
END SUBROUTINE ECOPTRA
