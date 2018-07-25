SUBROUTINE CDSTA

!**** *CDSTA*  - START THE ADJOINT INTEGRATION

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CDSTA

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      D. Dee   :  04-01-23 Variational bias correction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P.Burton :  29-09-04 P.Burton LVARBC cleanup
!      Y.Tremolet    23-Jul-2004 Model error
!      K.Yessad :  Sep 2010 Organigramme simplification + cleanings.
!      M.Fisher 15-Feb-2013 : Introduce CVA_DATA
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMVRTL  , ONLY : LIDMODEL
USE YOMGMV5  , ONLY : GMV_DEPART, GMVS_DEPART
USE YOMGFL   , ONLY : GFL
USE YOMGFL5  , ONLY : GFL_DEPART
USE YOM_YGFL , ONLY : YQ, YO3, YAERO, NAERO, YGHG, NGHG, YGRG, NGRG, YCHEM, NCHEM
USE YOMVAR   , ONLY : LMODERR, LVARBC, LTOVSCV, LCVALPHA
USE YOMALPHA, ONLY :  SPALPHA,GPALPHA,ALPHA_CV
USE YEMENSHYB, ONLY : N_SCALES
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR

USE YOMCVA   , ONLY : CVA_DATA
USE YOMSATS  , ONLY : TOVSCVX
USE YOMDIMV  , ONLY : NFLEVL
USE YOMSP    , ONLY : SPA1
USE VARBC_SETUP, ONLY : YVARBC, NOBGROUP, NOBPARAM
USE GRIDPOINT_FIELDS_MIX, ONLY: ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD, ONLY: ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jj, jg, JAERO, JGHG, JGRG, JCHEM
INTEGER(KIND=JPIM) :: JMEMB,JSCALE,JJS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suspe0.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CDSTA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    SET TO 0  Spectral array.
!              -------------------------

IF (NCONF/100 /= 4 .AND. NCONF/100 /= 6) THEN
  CALL SUSPE0
  IF (LELAM) SPA1(1:NFLEVL,1:2)=0.0_JPRB

  IF (YQ%LGP)  GFL(:,:,YQ%MP,:)=0.0_JPRB
  IF (YO3%LGP) GFL(:,:,YO3%MP,:)=0.0_JPRB
   
  DO JAERO=1,NAERO
   IF(YAERO(JAERO)%LGP) GFL(:,:,YAERO(JAERO)%MP,:)=0.0_JPRB
  ENDDO
  DO JGHG=1,NGHG
     IF(YGHG(JGHG)%LGP) GFL(:,:,YGHG(JGHG)%MP,:)=0.0_JPRB
  ENDDO
  DO JGRG=1,NGRG
     IF(YGRG(JGRG)%LGP) GFL(:,:,YGRG(JGRG)%MP,:)=0.0_JPRB
  ENDDO
  DO JGRG=1,NCHEM
     IF(YCHEM(JCHEM)%LGP) GFL(:,:,YCHEM(JCHEM)%MP,:)=0.0_JPRB
  ENDDO

  IF (LMODERR) THEN
    DO jj=1,NDIM_MODERR
      SPMODERR(jj)=0.0_JPRB
      GPMODERR(jj)=0.0_JPRB
    ENDDO
  ENDIF
  IF (LCVALPHA) THEN
   ALPHA_CV=0.0_JPRB 
   DO JMEMB=1,CVA_DATA%NALPHA
    DO JSCALE=1,N_SCALES
      JJS=(JMEMB-1)*N_SCALES+JSCALE 
      SPALPHA(JJS)=0.0_JPRB
      GPALPHA(JJS)=0.0_JPRB
    ENDDO
   ENDDO
  ENDIF
ENDIF

IF (LIDMODEL) THEN
  IF(.NOT.ASSOCIATED(GMV_DEPART)) CALL ABOR1('CDSTA:GMV_DEPART NOT ALLOCATED')
  GMV_DEPART (:,:,:,:) = 0.0_JPRB
  GMVS_DEPART(:,:,:)   = 0.0_JPRB
  GFL_DEPART (:,:,:,:) = 0.0_JPRB
ENDIF
IF (LVARBC) THEN
  IF (NOBPARAM/=CVA_DATA%NVAPARAM) &
   & CALL ABOR1('CDSTA: Parameter section of control variable wrong length')  
  DO jg = 1, NOBGROUP
    YVARBC(jg)%APARAMS(:) = 0.0_JPRB
  ENDDO
ENDIF
IF (LTOVSCV) TOVSCVX=0.0_JPRB

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CDSTA',1,ZHOOK_HANDLE)
END SUBROUTINE CDSTA
