SUBROUTINE CLIMAER_LAYER(YDSURF, KDIM, PAUX, STATE, PSURF, GEMSL)

!**** *CLIMAER_LAYER* - Layer routine calling aerosol climatology

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variable for general auxiliary quantities
! state    : Derived variable for model state

!     ==== Input/output ====
! PSURF    : Derived variable for general surface quantities
! GEMSL    : Derived variables for local GEMS quantities


!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-12-04  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------

!-----------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  , ONLY : JPIM , JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER , ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
   & SURF_AND_MORE_TYPE, GEMS_LOCAL_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOERAD   , ONLY : YRERAD
USE YOECLDP  , ONLY : YRECLDP, NCLDQR, NCLDQS, NCLDQI, NCLDQL

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JL, JK, JAER
REAL(KIND=JPRB) :: ZDUM(KDIM%KLON,KDIM%KLEV), ZDUMAER(KDIM%KLON,KDIM%KLEV,12)
REAL(KIND=JPRB) :: ZTH(KDIM%KLON,KDIM%KLEV+1)
REAL(KIND=JPRB) :: ZQAER(KDIM%KLON,6,KDIM%KLEV), ZTAER(KDIM%KLON,6)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "radaca.intfb.h"
#include "claervis.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLIMAER_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(LAERCLIM=>YRERAD%LAERCLIM, LECSRAD=>YRERAD%LECSRAD, &
 & NCSRADF=>YRERAD%NCSRADF, &
 & YSD_VD=>YDSURF%YSD_VD, YSP_RR=>YDSURF%YSP_RR, &
 & TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         0.     Preliminary computation

DO JK=2,KDIM%KLEV
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    ZTH(JL,JK)=(STATE%T(JL,JK-1)*PAUX%PAPRSF(JL,JK-1)&
      & *(PAUX%PAPRSF(JL,JK)-PAUX%PAPRS(JL,JK))&
      & +STATE%T(JL,JK)*PAUX%PAPRSF(JL,JK)*(PAUX%PAPRS(JL,JK)-PAUX%PAPRSF(JL,JK-1)))&
      & *(1.0_JPRB/(PAUX%PAPRS(JL,JK)*(PAUX%PAPRSF(JL,JK)-PAUX%PAPRSF(JL,JK-1))))  
  ENDDO
ENDDO
DO JL=KDIM%KIDIA,KDIM%KFDIA
  ZTH(JL,1)=STATE%T(JL,1)-PAUX%PAPRSF(JL,1)*(STATE%T(JL,1)-ZTH(JL,2))&
    & /(PAUX%PAPRSF(JL,1)-PAUX%PAPRS(JL,2))  
  ZTH(JL,KDIM%KLEV+1)=PSURF%PSP_RR(JL,YSP_RR%YT%MP9)
ENDDO

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL RADACA & CLAERVIS

CALL  RADACA ( KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, &
 & PAUX%PAPRS, PAUX%PGELAM, PAUX%PGEMU, &
 & PAUX%PCLON, PAUX%PSLON , ZTH  , &
 & ZQAER, ZDUMAER, ZDUM , GEMSL%ZCLAERS , &
 & PSURF%PSD_VD(:,YSD_VD%YODTO%MP), PSURF%PSD_VD(:,YSD_VD%YODSS%MP), PSURF%PSD_VD(:,YSD_VD%YODDU%MP),&
 & PSURF%PSD_VD(:,YSD_VD%YODOM%MP), PSURF%PSD_VD(:,YSD_VD%YODBC%MP), PSURF%PSD_VD(:,YSD_VD%YODSU%MP))


CALL  CLAERVIS ( KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, &
 & GEMSL%ZCLAERS, STATE%A, STATE%CLD(:,:,NCLDQL), STATE%CLD(:,:,NCLDQI),&
 & STATE%CLD(:,:,NCLDQR),  STATE%CLD(:,:,NCLDQS), PAUX%PAPRSF, STATE%T, &
 & GEMSL%ZVISICL )     

!-- for diagnostics only: store the 2D distribution of climatological aerosols in EXTRA fields    
IF (LECSRAD .AND. NCSRADF == 1 .AND. LAERCLIM) THEN
  DO JAER=1,6
    ZTAER(KDIM%KIDIA:KDIM%KFDIA,JAER)=0._JPRB        
    DO JK=1,KDIM%KLEV
      DO JL=KDIM%KIDIA,KDIM%KFDIA    
        ZTAER(JL,JAER)=ZTAER(JL,JAER)+ZQAER(JL,JAER,JK)
      ENDDO
    ENDDO
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      PSURF%PSD_XA(JL,JAER+8,14)=PSURF%PSD_XA(JL,JAER+8,14)+ZTAER(JL,JAER)*TSPHY
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CLIMAER_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CLIMAER_LAYER
