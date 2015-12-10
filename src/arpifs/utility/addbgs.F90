SUBROUTINE ADDBGS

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
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP    , ONLY : NPSP
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPA3, SPA2, SPA1, SPGFL
USE YOMSPJB  , ONLY : SP7A3, SP7A2, SP7A1, GP7A3
USE YOMVAR   , ONLY : LTOVSCV  ,LTSCV, LTWANA
USE YOMSATS  , ONLY : TOVSCVX  ,TOVSCVBG
USE YOMDIMV  , ONLY : NFLEVG
USE YOMANCS  , ONLY : RMDI
USE YOM_YGFL , ONLY : YQ
USE YOMGFL   , ONLY : GFL
USE YOMJG    , ONLY : JB_STRUCT
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOMTS    , ONLY : TSCVX    ,TSCVBG

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JFIELD, IPTBG, IPT, IBL, ICEND, JKGLO
INTEGER(KIND=JPIM) :: JROF, JLEV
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

    IF (NPSP>0) THEN
      SPA2(:,IPT) = SPA2(:,IPT) + SP7A2(:,IPTBG)
    ENDIF

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN

    SPA3(:,:,IPT) = SPA3(:,:,IPT) + SP7A3(:,:,IPTBG)

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    SPGFL(:,:,IPT) = SPGFL(:,:,IPT) + SP7A3(:,:,IPTBG)

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    DO JLEV=1,NFLEVG
      DO JROF=1,ICEND
       GFL(JROF,JLEV,IPT,IBL) = GFL(JROF,JLEV,IPT,IBL) & 
              & + GP7A3(JROF,JLEV,IPTBG,IBL)
        if (LTWANA.AND.(IPT.eq.YQ%MP)) GFL(JROF,JLEV,IPT,IBL) = &
              & MAX(GFL(JROF,JLEV,IPT,IBL),0._JPRB)  
      ENDDO
    ENDDO
ENDDO
!   GFL(:,:,IPT,:) = GFL(:,:,IPT,:) + GP7A3(:,:,IPTBG,:)

  ELSE

    WRITE (NULOUT,*) 'CAN''T MATCH BG FIELD WITH MODEL FIELD : ',JFIELD
    CALL ABOR1 ('CAN''T MATCH BG FIELD WITH MODEL FIELD')

  ENDIF
ENDDO

!     1-D FIELDS
IF (LELAM) THEN
  SPA1(:,:) = SPA1(:,:) + SP7A1(:,:)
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
