SUBROUTINE SUSPECABLD(PSPVOR,PSPDIV,PSPT,PSPGFL,&
                  &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPVDAUX,LDINOR)


#include "tsmbkind.h"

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
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
REAL_B,    INTENT(INOUT) :: PSPVOR(NFLSUR,NSPEC2),PSPDIV(NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPT  (NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPGFL  (NFLSUR,NSPEC2,YGFL%NUMSPFLDS)
REAL_B,    INTENT(INOUT) :: PSPSP (NSPEC2),PSPOR(NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPSPD(NFLSUR,NSPEC2),PSPSVD(NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPVDAUX(NFLSUR,NSPEC2)
LOGICAL,   INTENT(IN)    :: LDINOR

!      -----------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZSPVOR(NFLSUR,NSPEC2),ZSPDIV(NFLSUR,NSPEC2)
REAL_B :: ZSPT  (NFLSUR,NSPEC2),ZSPGFL  (NFLSUR,NSPEC2,YGFL%NUMSPFLDS)
REAL_B :: ZSPSPD(NFLSUR,NSPEC2),ZSPSVD(NFLSUR,NSPEC2)
REAL_B :: ZSPVDAUX(NFLSUR,NSPEC2)
REAL_B :: ZSPSP (NSPEC2),ZSPOR(NSPEC2)
REAL_B :: ZSPUB (NFLSUR),ZSPVB(NFLSUR)

! * LOCAL REAL SCALARS:
REAL_B :: ZEPS

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IFILE, JS, JVAR,JGFL

! * LOCAL LOGICAL SCALARS:
LOGICAL   :: LLDATA

!      -----------------------------------------------------------

INTERFACE
#include "suspeca.h"
END INTERFACE

!      -----------------------------------------------------------


!*       1. READ SECOND FILE
!           ----------------
CALL ABOR1('SUSPECABLD: The call to this routine needs changing/GFl')
IFILE=4
CALL SUSPECA(IFILE,LLDATA,ZSPVOR,ZSPDIV,ZSPT,ZSPGFL,&
 &ZSPSP,ZSPOR,ZSPSPD,ZSPSVD,ZSPVDAUX,ZSPUB,ZSPVB,LDINOR)

!*       2. BLEND IF POSSIBLE
!           -----------------

IF (LLDATA) THEN
! Before blending, control the matching of orographies : 
  ZEPS=EPSILON(_ONE_)*1000._JPRB
  DO JS=1,NSPEC2
    IF (ABS(PSPOR(JS)-ZSPOR(JS)).GT.ZEPS) THEN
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
    IF (NBSETSP.EQ.MYSETV) THEN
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


RETURN

END SUBROUTINE SUSPECABLD
