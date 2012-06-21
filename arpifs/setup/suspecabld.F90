SUBROUTINE SUSPECABLD(PSPVOR,PSPDIV,PSPT,PSPGFL,&
 & PSPSP,PSPOR,PSPSPD,PSPSVD,PSPVDAUX,LDINOR)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2  ,NFLSUR 
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : LNHDYN   ,LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP
USE YOM_YGFL , ONLY : YGFL

#ifdef DOC

!**** *SUSPECABLD*  - Initialize the spectral fields from FA (Arpege or Aladin)
!                     by blending two files

!     Purpose.
!     --------
!         to blend two files Arpege or Aladin

!**   Interface.
!     ----------
!        *CALL* *SUSPECABLD(.....)*

!        Explicit arguments :
!        --------------------
!        PSPVOR etc. - spectral fields
!        LDINOR - switch for initializing the orography

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        EBLEND
!        SUSPECA

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 99-04-23 (from suspecasm/dm)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(NFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(NFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT(NFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(NFLSUR,NSPEC2,YGFL%NUMSPFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPOR(NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPD(NFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVD(NFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVDAUX(NFLSUR,NSPEC2) 
LOGICAL           ,INTENT(IN)    :: LDINOR 
!      -----------------------------------------------------------

REAL(KIND=JPRB) :: ZSPVOR(NFLSUR,NSPEC2),ZSPDIV(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZSPT  (NFLSUR,NSPEC2),ZSPGFL  (NFLSUR,NSPEC2,YGFL%NUMSPFLDS)
REAL(KIND=JPRB) :: ZSPSPD(NFLSUR,NSPEC2),ZSPSVD(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZSPVDAUX(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZSPSP (NSPEC2),ZSPOR(NSPEC2)
REAL(KIND=JPRB) :: ZSPUB (NFLSUR),ZSPVB(NFLSUR)

REAL(KIND=JPRB) :: ZEPS

INTEGER(KIND=JPIM) :: IFILE, JS,JGFL

LOGICAL   :: LLDATA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "abor1.intfb.h"
#include "suspeca.intfb.h"

!      -----------------------------------------------------------

!*       1. READ SECOND FILE
!           ----------------
IF (LHOOK) CALL DR_HOOK('SUSPECABLD',0,ZHOOK_HANDLE)
CALL ABOR1('SUSPECABLD: The call to this routine needs changing/GFl')
IFILE=4
CALL SUSPECA(IFILE,LLDATA,ZSPVOR,ZSPDIV,ZSPT,ZSPGFL,&
 & ZSPSP,ZSPOR,ZSPSPD,ZSPSVD,ZSPVDAUX,ZSPUB,ZSPVB,LDINOR)  

!*       2. BLEND IF POSSIBLE
!           -----------------

IF (LLDATA) THEN
! Before blending, control the matching of orographies : 
  ZEPS=EPSILON(1.0_JPRB)*1000._JPRB
  DO JS=1,NSPEC2
    IF (ABS(PSPOR(JS)-ZSPOR(JS)) > ZEPS) THEN
      CALL ABOR1('SUSPECABLD : SPECTRAL OROG. MISMATCH')
    ENDIF
  ENDDO
  IF (LELAM) THEN
    IF (NFLEVL > 0) THEN
      CALL EBLEND(NFLSUR,NFLEVL,PSPVOR,ZSPVOR)
      CALL EBLEND(NFLSUR,NFLEVL,PSPDIV,ZSPDIV)
      WRITE(NULOUT,*) 'VORT AND DIV ARE BLENDED'
      CALL EBLEND(NFLSUR,NFLEVL,PSPT,ZSPT)
      WRITE(NULOUT,*) ' TEMPERATURE IS BLENDED'
      DO JGFL=1,YGFL%NUMSPFLDS
        CALL EBLEND(NFLSUR,NFLEVL,PSPGFL(:,:,JGFL),ZSPGFL(:,:,JGFL))
        WRITE(NULOUT,*) ' GFL IS BLENDED ',JGFL
      ENDDO
      IF (LNHDYN) THEN
        CALL EBLEND(NFLSUR,NFLEVL,PSPSPD,ZSPSPD)
        CALL EBLEND(NFLSUR,NFLEVL,PSPSVD,ZSPSVD)
        IF (NVDVAR==4) THEN
          CALL EBLEND(NFLSUR,NFLEVL,PSPVDAUX,ZSPVDAUX)
        ENDIF
        WRITE(NULOUT,*) 'NONHYD. VARIABLES ARE BLENDED'
      ENDIF
    ENDIF
    IF (NBSETSP == MYSETV) THEN
      CALL EBLEND(1,1,PSPSP,ZSPSP)
      WRITE(NULOUT,*) ' SURFACE PRESSURE IS BLENDED'
    ENDIF
  ELSE
    WRITE(NULOUT,*) 'SUSPECABLD : BLENDING NOT IMPLEMENTED IN ARPEGE'
    CALL ABOR1('SUSPECABLD : ABOR1 CALLED')
  ENDIF
ELSE
  WRITE(NULOUT,*) 'SUSPECABLD : ABORT BLENDING'
ENDIF

IF (LHOOK) CALL DR_HOOK('SUSPECABLD',1,ZHOOK_HANDLE)

END SUBROUTINE SUSPECABLD
