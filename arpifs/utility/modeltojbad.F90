SUBROUTINE MODELTOJBAD(YDGFL,YDSPJB)

!**** *MODELTOJBAD * - Routine to transfer model state fields tocontrol variable spectral fields
!                       - ADJOINT

!     Purpose.
!     --------
!           Transfer from SPA3JB, SPA2JB and SPA1JB
!           to SPA3, SPA2, SPA1 and possibly GFL
!           (Adjoint of MODELTOJB)

!**   Interface.
!     ----------
!        *CALL* *MODELTOJBAD*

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
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMSP    , ONLY : SPA3
USE YOMMP    , ONLY : YRMP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LELAM
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPJB
INTEGER(KIND=JPIM) :: JFIELD, IPT, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "dir_transad.h"


#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('MODELTOJBAD',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NRESOL=>YRDIM%NRESOL, &
 & GFL=>YDGFL%GFL, &
 & NBSETLEV=>YRMP%NBSETLEV, NPSP=>YRMP%NPSP)

!-- SPA1 is a special case!

IF (LELAM) SPA3%SP1D(:,:) = YDSPJB%SP1D(:,:)

!--- Loop over Jb variables

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IPT   = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN

    IF (NPSP>0) THEN
      SPA3%SP2D(:,IPT)=YDSPJB%SP2D(:,IPTJB)
      YDSPJB%SP2D(:,IPTJB) = 0.0_JPRB
    ENDIF

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN

    SPA3%SP3D(:,:,IPT) = YDSPJB%SP3D(:,:,IPTJB)
    YDSPJB%SP3D(:,:,IPTJB) = 0.0_JPRB

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    SPA3%GFL(:,:,IPT) = YDSPJB%SP3D(:,:,IPTJB)
    YDSPJB%SP3D(:,:,IPTJB) = 0.0_JPRB

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
    GFL(:,:,IPT,:)= 0.0_JPRB 
    CALL DIR_TRANSAD (PSPSCALAR=YDSPJB%SP3D(:,:,IPTJB), PGP=GFL(:,:,IPT,:), &
                    & KVSETSC=NBSETLEV, KRESOL=NRESOL, KPROMA=NPROMA)
    YDSPJB%SP3D(:,:,IPTJB) = 0.0_JPRB

  ELSE

    WRITE (NULOUT,*) 'DON''T KNOW WHERE TO GET JB MODEL FIELD : ',JFIELD
    CALL ABOR1 ('DON''T KNOW WHERE TO GET JB MODEL FIELD')

  ENDIF
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MODELTOJBAD',1,ZHOOK_HANDLE)

END SUBROUTINE MODELTOJBAD
