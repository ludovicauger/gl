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
USE YOMGMV5  , ONLY : YRGMV5
USE YOMGFL   , ONLY : YRGFL
USE YOMGFL5  , ONLY : YRGFL5
USE YOM_YGFL , ONLY : YGFL
USE YOMVAR   , ONLY : LMODERR, LVARBC, LTOVSCV
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR
USE YOMCVA   , ONLY : CVA_DATA
USE YOMSATS  , ONLY : TOVSCVX
USE YOMDIMV  , ONLY : YRDIMV
USE YOMSP    , ONLY : SPA3
USE VARBC_SETUP, ONLY : YVARBC, NOBGROUP, NOBPARAM
USE GRIDPOINT_FIELDS_MIX, ONLY: ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jj, jg, JAERO, JGHG, JGRG, JCHEM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suspe0.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, &
 & GMV_DEPART=>YRGMV5%GMV_DEPART, GMVS_DEPART=>YRGMV5%GMVS_DEPART, &
 & GFL_DEPART=>YRGFL5%GFL_DEPART, &
 & YGRG=>YGFL%YGRG, YAERO=>YGFL%YAERO, YGHG=>YGFL%YGHG, NGRG=>YGFL%NGRG, &
 & NGHG=>YGFL%NGHG, NAERO=>YGFL%NAERO, YCHEM=>YGFL%YCHEM, YQ=>YGFL%YQ, &
 & NCHEM=>YGFL%NCHEM, YO3=>YGFL%YO3, &
 & GFL=>YRGFL%GFL)
IF (LHOOK) CALL DR_HOOK('CDSTA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    SET TO 0  Spectral array.
!              -------------------------

IF (NCONF/100 /= 4 .AND. NCONF/100 /= 6) THEN
  CALL SUSPE0
  IF (LELAM) SPA3%SP1D(1:NFLEVL,1:2)=0.0_JPRB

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
  DO JCHEM=1,NCHEM
     IF(YCHEM(JCHEM)%LGP) GFL(:,:,YCHEM(JCHEM)%MP,:)=0.0_JPRB
  ENDDO

  IF (LMODERR) THEN
    DO jj=1,NDIM_MODERR
      SPMODERR(jj)=0.0_JPRB
      GPMODERR(jj)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

IF (LIDMODEL) THEN
  IF(.NOT.ALLOCATED(YRGMV5%GMV_DEPART)) CALL ABOR1('CDSTA:GMV_DEPART NOT ALLOCATED')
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
END ASSOCIATE
END SUBROUTINE CDSTA
