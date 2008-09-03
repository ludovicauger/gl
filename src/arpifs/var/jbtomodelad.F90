SUBROUTINE JBTOMODELAD(YDSPJB,PGP3,PGP2)

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SPA3,   SPA2,   SPA1, SPGFL
USE YOMGFL   , ONLY : GFL
USE YOMMP    , ONLY : NPSP
USE YOMJG    , ONLY : N_SPJB_VARS, SPJB_VARS_INFO
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFLEVG
USE SPECTRAL_FIELDS_MOD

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
REAL(KIND=JPRB), INTENT(OUT) :: PGP3(:,:,:),PGP2(:,:,:)

INTEGER(KIND=JPIM) :: JFIELD, IPT, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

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

    PGP3(:,1+(IPTJB-1)*NFLEVG:IPTJB*NFLEVG,:) = GFL(:,:,IPT,:)
    GFL(:,:,IPT,:) = 0.0_JPRB
  ELSE

    WRITE (NULOUT,*) 'DON''T KNOW WHERE TO PUT JB MODEL FIELD : ',JFIELD
    CALL ABOR1 ('DON''T KNOW WHERE TO PUT JB MODEL FIELD')

  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('JBTOMODELAD',1,ZHOOK_HANDLE)
END SUBROUTINE JBTOMODELAD
