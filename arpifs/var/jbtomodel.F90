SUBROUTINE JBTOMODEL(YDSPJB,PGP3,PGP2)

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVG
USE YOMSP    , ONLY : SPA3,   SPA2,   SPA1, SPGFL
USE YOMGFL   , ONLY : GFL
USE YOMMP    , ONLY : NPSP
USE YOMJG    , ONLY : N_SPJB_VARS, SPJB_VARS_INFO
USE YOMCT0   , ONLY : LELAM
USE SPECTRAL_FIELDS_MOD

#ifdef DOC

!**** *JBTOMODEL * - Routine to transfer control variable spectral fields
!                    to model state fields

!     Purpose.
!     --------
!           Transfer for SPA3JB, SPA2JB and SPA1JB
!           to SPA3, SPA2, SPA1 and possibly GFL

!**   Interface.
!     ----------
!        *CALL* *JBTOMODEL*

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
!        M. Fisher  31-01-2008   PGP3, PGP2

#endif

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSPJB
REAL(KIND=JPRB), INTENT(IN) :: PGP3(:,:,:),PGP2(:,:,:)

INTEGER(KIND=JPIM) :: JFIELD, IPT, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('JBTOMODEL',0,ZHOOK_HANDLE)

!--- Loop over Jb variables

DO JFIELD=1,N_SPJB_VARS
  IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB
  IPT   = SPJB_VARS_INFO(JFIELD)%IPT

  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN

    IF (NPSP>0) THEN
      SPA2(:,IPT)= YDSPJB%SP2D(:,IPTJB)
    ENDIF

  ELSEIF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN

    SPA3(:,:,IPT)= YDSPJB%SP3D(:,:,IPTJB)

  ELSEIF (SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    SPGFL(:,:,IPT)= YDSPJB%SP3D(:,:,IPTJB)

  ELSEIF (SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN

    GFL(:,:,IPT,:) = PGP3(:,1+(IPTJB-1)*NFLEVG:IPTJB*NFLEVG,:)
  ELSE

    WRITE (NULOUT,*) 'DON''T KNOW WHERE TO PUT JB MODEL FIELD : ',JFIELD
    CALL ABOR1 ('DON''T KNOW WHERE TO PUT JB MODEL FIELD')

  ENDIF
ENDDO

!-- SPA1 is a special case!

IF (LELAM) SPA1(:,:)=YDSPJB%SP1D(:,:)

IF (LHOOK) CALL DR_HOOK('JBTOMODEL',1,ZHOOK_HANDLE)

END SUBROUTINE JBTOMODEL
