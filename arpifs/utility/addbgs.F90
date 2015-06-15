SUBROUTINE ADDBGS(YDGFL)

!**** *ADDBGS* - Routine to ADD FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ADDBGS*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      W. HECKLEY  *ECMWF*
!      Original : 91-02-20

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------------

USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP    , ONLY : YRMP
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPA3
USE YOMSPJB  , ONLY : SPA7, GP7A3
USE YOMVAR   , ONLY : LTOVSCV, LTSCV
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVBG
USE YOMANCS  , ONLY : RMDI
USE YOMJG    , ONLY : JB_STRUCT
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMTS    , ONLY : TSCVX, TSCVBG
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
INTEGER(KIND=JPIM) :: JFIELD, IPTBG, IPT, IBL, ICEND, JKGLO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*    1.    ADD THE BACKGROUND TO THE SP3 ARRAYS
!           ------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDBGS',0,ZHOOK_HANDLE)

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTBG = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG
  IPT   = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN

    IF (YRMP%NPSP>0) THEN
      SPA3%SP2D(:,IPT) = SPA3%SP2D(:,IPT) + SPA7%SP2D(:,IPTBG)
    ENDIF

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN

    SPA3%SP3D(:,:,IPT) = SPA3%SP3D(:,:,IPT) + SPA7%SP3D(:,:,IPTBG)

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    SPA3%GFL(:,:,IPT) = SPA3%GFL(:,:,IPT) + SPA7%SP3D(:,:,IPTBG)

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN

  DO JKGLO=1,YRGEM%NGPTOT,YRDIM%NPROMA
    ICEND=MIN(YRDIM%NPROMA,YRGEM%NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YRDIM%NPROMA+1
    YDGFL%GFL(1:ICEND,:,IPT,IBL) = YDGFL%GFL(1:ICEND,:,IPT,IBL) + GP7A3(1:ICEND,:,IPTBG,IBL)
  ENDDO
!   YRGFL%GFL(:,:,IPT,:) = YRGFL%GFL(:,:,IPT,:) + GP7A3(:,:,IPTBG,:)

  ELSE

    WRITE (NULOUT,*) 'CAN''T MATCH BG FIELD WITH MODEL FIELD : ',JFIELD
    CALL ABOR1 ('CAN''T MATCH BG FIELD WITH MODEL FIELD')

  ENDIF
ENDDO

!     1-D FIELDS
IF (LELAM) THEN
  SPA3%SP1D(:,:) = SPA3%SP1D(:,:) + SPA7%SP1D(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF (LTOVSCV) THEN
  WHERE(TOVSCVBG(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)+TOVSCVBG(:,:)
ENDIF

!     TS CONTROL VARIABLE
IF(LTSCV) THEN
  WHERE(TSCVBG(:) /= RMDI) TSCVX(:)=TSCVX(:)+TSCVBG(:)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDBGS',1,ZHOOK_HANDLE)
END SUBROUTINE ADDBGS
