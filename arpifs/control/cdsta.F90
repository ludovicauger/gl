SUBROUTINE CDSTA(YDMTRAJ,YDGFL)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE MTRAJ_MOD  , ONLY : MTRAJ
USE YOMGFL     , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMVRTL  , ONLY : LIDMODEL
USE YOMVRTLX , ONLY : L801TL
USE YOM_YGFL , ONLY : YGFL
USE YOMVAR   , ONLY : LMODERR, LVARBC, LTOVSCV
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR
USE YOMCVA   , ONLY : CVA_DATA
USE YOMSATS  , ONLY : TOVSCVX
USE YOMDIMV  , ONLY : YRDIMV
USE YOMSP    , ONLY : SPA3
USE VARBC_TABLE, ONLY : YVARBC
USE VARBC_SETUP, ONLY : NOBGROUP, NOBPARAM
USE GRIDPOINT_FIELDS_MIX, ONLY: ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
INTEGER(KIND=JPIM) :: JJ, JG, JAERO, JGHG, JCHEM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suspe0.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CDSTA',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5)
ASSOCIATE(NAERO=>YGFL%NAERO, NCHEM=>YGFL%NCHEM, NGHG=>YGFL%NGHG, &
 & YAERO=>YGFL%YAERO, YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, &
 & YQ=>YGFL%YQ, &
 & NFLEVL=>YRDIMV%NFLEVL, &
 & GFL=>YDGFL%GFL, &
 & GFL_DEPART=>YDGFL5%GFL_DEPART, &
 & GMVS_DEPART=>YDGMV5%GMVS_DEPART)
!     ------------------------------------------------------------------

!*       1.    SET TO 0  Spectral array.
!              -------------------------

IF (NCONF/100 /= 4 .AND. NCONF/100 /= 6 .AND. .NOT. L801TL) THEN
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
  DO JCHEM=1,NCHEM
     IF(YCHEM(JCHEM)%LGP) GFL(:,:,YCHEM(JCHEM)%MP,:)=0.0_JPRB
  ENDDO

  IF (LMODERR) THEN
    DO JJ=1,NDIM_MODERR
      SPMODERR(JJ)=0.0_JPRB
      GPMODERR(JJ)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

IF (LIDMODEL) THEN
  IF(.NOT.ALLOCATED(YDGMV5%GMV_DEPART)) CALL ABOR1('CDSTA:GMV_DEPART NOT ALLOCATED')
  YDGMV5%GMV_DEPART (:,:,:,:) = 0.0_JPRB
  GMVS_DEPART(:,:,:)   = 0.0_JPRB
  GFL_DEPART (:,:,:,:) = 0.0_JPRB
ENDIF
IF (LVARBC) THEN
  IF (NOBPARAM/=CVA_DATA%NVAPARAM) &
   & CALL ABOR1('CDSTA: Parameter section of control variable wrong length')  
  DO JG = 1, NOBGROUP
    YVARBC(JG)%APARAMS(:) = 0.0_JPRB
  ENDDO
ENDIF
IF (LTOVSCV) TOVSCVX=0.0_JPRB

!      -----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CDSTA',1,ZHOOK_HANDLE)
END SUBROUTINE CDSTA
