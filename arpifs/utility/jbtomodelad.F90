SUBROUTINE JBTOMODELAD(YDSPJB)

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NPROMA
USE YOMSP    , ONLY : SPA3,   SPA2,   SPA1, SPGFL
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMMP    , ONLY : NPSP
USE YOMJG    , ONLY : N_SPJB_VARS, SPJB_VARS_INFO
USE YOMCT0   , ONLY : LELAM
USE SPECTRAL_FIELDS

#ifdef DOC

!**** *JBTOMODELAD * - Routine to transfer control variable spectral fields
!                      to model state fields - ADJOINT

!     Purpose.
!     --------
!           Transfer to SPA3JB, SPA2JB and SPA1JB
!           from SPA3, SPA2, SPA1 and possibly GFL
!           (Adjoint of JBTOMODEL)

!**   Interface.
!     ----------
!        *CALL* *JBTOMODELAD*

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
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 2004-10-26
!        Mike Fisher : 2005-06-08 Generalize Jb for GEMS
!        C. Fischer 21-May-2005  Aladin spectral transforms added

#endif

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPJB

INTEGER(KIND=JPIM) :: JFIELD, IPT, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
END INTERFACE


#include "abor1.intfb.h"
#include "etransinv_jbtomodelad.intfb.h"
#include "transinv_jbtomodelad.intfb.h"

IF (LHOOK) CALL DR_HOOK('JBTOMODELAD',0,ZHOOK_HANDLE)

!-- SPA1 is a special case!

IF (LELAM) YDSPJB%SP1D(:,:) = SPA1(:,:)

!--- Loop over Jb variables

DO JFIELD=1,N_SPJB_VARS
  IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB
  IPT   = SPJB_VARS_INFO(JFIELD)%IPT

  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN

    IF (NPSP>0) THEN
      YDSPJB%SP2D(:,IPTJB)= SPA2(:,IPT)
      SPA2(:,IPT) = 0.0_JPRB
    ENDIF

  ELSEIF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN

    YDSPJB%SP3D(:,:,IPTJB)= SPA3(:,:,IPT)
    SPA3(:,:,IPT) = 0.0_JPRB

  ELSEIF (SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    YDSPJB%SP3D(:,:,IPTJB)= SPGFL(:,:,IPT)
    SPGFL(:,:,IPT) = 0.0_JPRB

  ELSEIF (SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN

    YDSPJB%SP3D(:,:,IPTJB)=0._JPRB
  
    IF (LELAM) THEN
      CALL ETRANSINV_JBTOMODELAD (YDSPJB%SP3D(:,:,IPTJB),GFL(:,:,IPT,:))
    ELSE
      CALL TRANSINV_JBTOMODELAD (YDSPJB%SP3D(:,:,IPTJB),GFL(:,:,IPT,:))
    ENDIF
    GFL(:,:,IPT,:) = 0.0_JPRB

  ELSE

    WRITE (NULOUT,*) 'DON''T KNOW WHERE TO PUT JB MODEL FIELD : ',JFIELD
    CALL ABOR1 ('DON''T KNOW WHERE TO PUT JB MODEL FIELD')

  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('JBTOMODELAD',1,ZHOOK_HANDLE)
END SUBROUTINE JBTOMODELAD
