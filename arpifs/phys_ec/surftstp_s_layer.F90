SUBROUTINE SURFTSTP_S_LAYER(YDSURF,KDIM,PSURF,SURFL,LLKEYS,FLUX)

!**** *SURFTSTP_S_LAYER* - Layer routine calling time stepping of simplified surface scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions

!     ==== Input/output ====
! PSURF    : Derived variables for general surface quantities
! SURFL    : Derived variables for local surface quantities
! LLKEYS   : Derived variable with keys
! FLUX     : Derived variable for fluxes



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
!      Original : 2013-04-12 F. VANA (c) ECMWF

!     MODIFICATIONS.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------

!-----------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, &
   & KEYS_LOCAL_TYPE, FLUX_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOEPHY   , ONLY : YREPHY


!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT(INOUT) :: SURFL
TYPE (KEYS_LOCAL_TYPE)         , INTENT(INOUT) :: LLKEYS
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "surftstps.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFTSTP_S_LAYER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------


!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL SURFTSTPS

CALL SURFTSTPS(YDSURF=YREPHY%YSURF, KIDIA=KDIM%KIDIA, KFDIA=KDIM%KFDIA, &
  & KLON=KDIM%KLON, KLEVS=KDIM%KLEVS, KTILES=KDIM%KTILES,&
  & KSOTY=PSURF%ISOTY,&
  & PTSPHY=YRPHY2%TSPHY , PFRTI=SURFL%ZFRTI,&
  & PAHFSTI=PSURF%PAHFSTI, PEVAPTI=PSURF%PEVAPTI, PSSRFLTI=SURFL%ZFRSOTI,&
  & LDLAND=LLKEYS%LLLAND, LDSICE=LLKEYS%LLSICE, LDSI=YREPHY%LESICE, LDNH=LLKEYS%LLNH, &
  & PSNM1M=SURFL%ZSNM1M ,PTSNM1M=PSURF%PSP_SG(:,YDSURF%YSP_SG%YT%MP9), &
  & PRSNM1M=PSURF%PSP_SG(:,YDSURF%YSP_SG%YR%MP9), &
  & PTSAM1M=PSURF%PSP_SB(:,:,YDSURF%YSP_SB%YT%MP9), PTIAM1M=PSURF%PSP_SB(:,:,YDSURF%YSP_SB%YTL%MP9),&
  & PWLM1M=SURFL%ZWLM1M, PWSAM1M=PSURF%PSP_SB(:,:,YDSURF%YSP_SB%YQ%MP9),&
  & PHLICEM1M=PSURF%PSP_SL(:,YDSURF%YSP_SL%YLICD%MP),&
  & PRSFC=FLUX%PFPLCL(:,KDIM%KLEV),PRSFL=FLUX%PFPLSL(:,KDIM%KLEV),&
  & PSLRFL=FLUX%PFRTH(:,KDIM%KLEV), PSSFC=FLUX%PFPLCN(:,KDIM%KLEV), PSSFL=FLUX%PFPLSN(:,KDIM%KLEV),&
  & PCVL=PSURF%PCVL, PCVH=PSURF%PCVH, PWLMX=SURFL%ZWLMX , PEVAPSNW=SURFL%ZEVAPSNW,&
!-TENDENCIES OUTPUT
  & PTSNE1=PSURF%PTSNE1, PTSAE1=PSURF%PTSAE1, PTIAE1=PSURF%PTIAE1)


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SURFTSTP_S_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE SURFTSTP_S_LAYER
