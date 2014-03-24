SUBROUTINE MODELTOJB(YDSPJB)

!**** *MODELTOJB * - Routine to transfer model state fields to
!                     control variable spectral fields
!     Purpose.
!     --------
!           Transfer for 
!           SPA3, SPA2, SPA1 and possibly GFL
!           to SPA3JB, SPA2JB and SPA1JB
!**   Interface.
!     ----------
!         *CALL* *MODELTOJB*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Gabor Radnoti *ECMWF*

!     Modifications.
!     --------------
!        Original : 2007-01-30

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMSP    , ONLY : SPA3, SPA2, SPA1, SPGFL
USE YOMGFL   , ONLY : GFL
USE YOMMP    , ONLY : YRMP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LELAM
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPJB

INTEGER(KIND=JPIM) :: JFIELD, IPT, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "dir_trans.h"

#include "abor1.intfb.h"

ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NPSP=>YRMP%NPSP, NBSETLEV=>YRMP%NBSETLEV)
IF (LHOOK) CALL DR_HOOK('MODELTOJB',0,ZHOOK_HANDLE)

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IPT   = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN

    IF (NPSP>0) THEN
      YDSPJB%SP2D(:,IPTJB)= SPA2(:,IPT)
    ENDIF

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN

    YDSPJB%SP3D(:,:,IPTJB)=SPA3(:,:,IPT)

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    YDSPJB%SP3D(:,:,IPTJB)=SPGFL(:,:,IPT)
  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN

    CALL DIR_TRANS (PSPSCALAR=YDSPJB%SP3D(:,:,IPTJB), PGP=GFL(:,:,IPT,:), &
                  & KVSETSC=NBSETLEV, KPROMA=NPROMA)

  ELSE

    WRITE (NULOUT,*) 'DON''T KNOW WHERE TO GET JB MODEL FIELD : ',JFIELD
    CALL ABOR1 ('DON''T KNOW WHERE TO GET JB MODEL FIELD')

  ENDIF
ENDDO

!-- SPA1 is a special case!

IF (LELAM) YDSPJB%SP1D(:,:)=SPA1(:,:)

IF (LHOOK) CALL DR_HOOK('MODELTOJB',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE MODELTOJB
