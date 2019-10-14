SUBROUTINE CDSTA(YDGEOMETRY,YDMTRAJ,YDGFL,YDML_GCONF,YDSPEC,YDVARBC,YDTCV)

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
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument
!      O. Marsden    August 2016 Removed use of SPA3, replaced by explicit YDSPEC argument
!     ------------------------------------------------------------------

<<<<<<< HEAD
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MTRAJ_MOD  , ONLY : MTRAJ
USE YOMGFL     , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMVRTL  , ONLY : LIDMODEL
USE YOMVRTLX , ONLY : L801TL
USE YOM_YGFL , ONLY : YGFL
USE YOMVAR   , ONLY : LMODERR, LVARBC, LTOVSCV, LCVALPHA
USE YOMALPHA, ONLY :  SPALPHA,GPALPHA,ALPHA_CV
USE YEMENSHYB, ONLY : N_SCALES
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR
USE YOMCVA   , ONLY : CVA_DATA
USE YOMSATS  , ONLY : TOVSCVX
USE YOMSP    , ONLY : SPA3
USE GRIDPOINT_FIELDS_MIX, ONLY: ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE VARBC_CLASS,ONLY: CLASS_VARBC
=======
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE MTRAJ_MOD              , ONLY : MTRAJ
USE YOMGFL                 , ONLY : TGFL
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMCT0                 , ONLY : NCONF, LELAM
USE YOMVRTL                , ONLY : LIDMODEL
USE YOMVRTLX               , ONLY : L801TL
USE YOMVAR                 , ONLY : LMODERR, LVARBC, LTOVSCV
USE YOMMODERR              , ONLY : NDIM_MODERR, SPMODERR, GPMODERR
USE GRIDPOINT_FIELDS_MIX   , ONLY : ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD    , ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS            , ONLY : CLASS_VARBC
USE TOVSCV_MOD             , ONLY : TOVSCV
>>>>>>> mf-CY46T1_bf.02

!     ------------------------------------------------------------------

IMPLICIT NONE
<<<<<<< HEAD
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
INTEGER(KIND=JPIM) :: JJ, JG, JAERO, JGHG, JCHEM
INTEGER(KIND=JPIM) :: JMEMB,JSCALE,JJS
=======
TYPE(GEOMETRY)               ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGFL)                   ,INTENT(INOUT) :: YDGFL
TYPE(MTRAJ)                  ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT) :: YDML_GCONF
TYPE(SPECTRAL_FIELD)         ,INTENT(INOUT)  :: YDSPEC
TYPE(CLASS_VARBC)            ,INTENT(INOUT),OPTIONAL  :: YDVARBC
TYPE(TOVSCV)                 ,INTENT(INOUT), OPTIONAL :: YDTCV


INTEGER(KIND=JPIM) :: JJ, JAERO, JGHG, JCHEM
>>>>>>> mf-CY46T1_bf.02
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suspe0.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CDSTA',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
  & YDGMV5=>YDMTRAJ%YRGMV5, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YGFL=>YDML_GCONF%YGFL)

ASSOCIATE(NAERO=>YGFL%NAERO, NCHEM=>YGFL%NCHEM, NGHG=>YGFL%NGHG, &
 & YAERO=>YGFL%YAERO, YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, &
 & YQ=>YGFL%YQ, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & GFL=>YDGFL%GFL, &
 & GFL_DEPART=>YDGFL5%GFL_DEPART, &
 & GMVS_DEPART=>YDGMV5%GMVS_DEPART)
!     ------------------------------------------------------------------

!*       1.    SET TO 0  Spectral array.
!              -------------------------

IF (NCONF/100 /= 4 .AND. NCONF/100 /= 6 .AND. .NOT. L801TL) THEN
  CALL SUSPE0(YDGEOMETRY,YDML_GCONF%YRDIMF,YDSPEC)
  IF (LELAM) YDSPEC%SP1D(1:NFLEVL,1:2)=0.0_JPRB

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
  IF(.NOT.ALLOCATED(YDGMV5%GMV_DEPART)) CALL ABOR1('CDSTA:GMV_DEPART NOT ALLOCATED')
  YDGMV5%GMV_DEPART (:,:,:,:) = 0.0_JPRB
  GMVS_DEPART(:,:,:)   = 0.0_JPRB
  GFL_DEPART (:,:,:,:) = 0.0_JPRB
ENDIF
IF (LVARBC) THEN
  IF(.NOT.PRESENT(YDVARBC)) CALL ABOR1('CDSTA - YDVARBC NEEDED')
  CALL YDVARBC%PARAM_ZERO
ENDIF
IF (LTOVSCV) THEN
  IF(.NOT.PRESENT(YDTCV)) CALL ABOR1('CDSTA - YDTCV NEEDED') 
  CALL YDTCV%ZERO_TOVSCV()
ENDIF
!      -----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CDSTA',1,ZHOOK_HANDLE)
END SUBROUTINE CDSTA
