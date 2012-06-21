SUBROUTINE SUSPECABLD(PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,PSPSV,&
                  &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPVDAUX,PSPO3,LDINOR)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFPASS   ,NSPEC2  ,NFLSUR    ,LSPQ     ,&
           &LSPL     ,LSPI     ,LSPO3
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : LNHDYN   ,LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP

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

LOGICAL,   INTENT(IN)    :: LDINOR
REAL_B,    INTENT(INOUT) :: PSPVOR(NFLSUR,NSPEC2),PSPDIV(NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPT  (NFLSUR,NSPEC2),PSPQ  (NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPW  (NFLSUR,NSPEC2),PSPS  (NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPSPD(NFLSUR,NSPEC2),PSPSVD(NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPVDAUX(NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPSV (NFLSUR,NSPEC2,NFPASS)
REAL_B,    INTENT(INOUT) :: PSPO3 (NFLSUR,NSPEC2)
REAL_B,    INTENT(INOUT) :: PSPSP (NSPEC2),PSPOR(NSPEC2)

REAL_B :: ZSPVOR(NFLSUR,NSPEC2),ZSPDIV(NFLSUR,NSPEC2)
REAL_B :: ZSPT  (NFLSUR,NSPEC2),ZSPQ  (NFLSUR,NSPEC2)
REAL_B :: ZSPW  (NFLSUR,NSPEC2),ZSPS  (NFLSUR,NSPEC2)
REAL_B :: ZSPSPD(NFLSUR,NSPEC2),ZSPSVD(NFLSUR,NSPEC2)
REAL_B :: ZSPVDAUX(NFLSUR,NSPEC2)
REAL_B :: ZSPSV (NFLSUR,NSPEC2,NFPASS)
REAL_B :: ZSPO3 (NFLSUR,NSPEC2)
REAL_B :: ZSPSP (NSPEC2),ZSPOR(NSPEC2)
REAL_B :: ZSPUB (NFLSUR),ZSPVB(NFLSUR)
REAL_B :: ZEPS

INTEGER_M :: IFILE, JS, JVAR
LOGICAL   :: LLDATA

INTERFACE
#include "suspeca.h"
END INTERFACE

!      -----------------------------------------------------------


!*       1. READ SECOND FILE
!           ----------------

IFILE=4
CALL SUSPECA(IFILE,LLDATA,ZSPVOR,ZSPDIV,ZSPT,ZSPQ,ZSPW,ZSPS,ZSPSV,&
 &ZSPSP,ZSPOR,ZSPSPD,ZSPSVD,ZSPVDAUX,ZSPO3,ZSPUB,ZSPVB,LDINOR)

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
      IF (LSPQ) THEN
        CALL EBLEND(NFLSUR,NFLEVL,PSPQ,ZSPQ)
        WRITE(NULOUT,*) ' HUMIDITY IS BLENDED'
      ENDIF
      IF (LSPL) THEN
        CALL EBLEND(NFLSUR,NFLEVL,PSPW,ZSPW)
        WRITE(NULOUT,*) ' LIQUID WATER IS BLENDED'
      ENDIF
      IF (LSPI) THEN
        CALL EBLEND(NFLSUR,NFLEVL,PSPS,ZSPS)
        WRITE(NULOUT,*) ' ICE IS BLENDED'
      ENDIF
      IF (LSPO3) THEN
        CALL EBLEND(NFLSUR,NFLEVL,PSPO3,ZSPO3)
        WRITE(NULOUT,*) ' OZONE IS BLENDED'
      ENDIF
      IF (NFPASS.GT.0) THEN
        DO JVAR=1,NFPASS
          CALL EBLEND(NFLSUR,NFLEVL,PSPSV(1,1,JVAR),ZSPSV(1,1,JVAR))
        ENDDO
        WRITE(NULOUT,*) ' PASSIVE SCALARS ARE BLENDED'
      ENDIF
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
