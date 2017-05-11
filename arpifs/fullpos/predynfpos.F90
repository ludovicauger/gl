SUBROUTINE PREDYNFPOS(YDGEOMETRY,YDMDDH,YDML_GCONF,YDSPEC,YDGMV,YDGFL,LDSPECTRAL,LDPACK)

!**** *PREDYNFPOS*  - Fullpos process

!     Purpose.
!     --------
!        To process Fullpos

!**   Interface.
!     ----------
!        *CALL* *PREDYNFPOS(...)

!        Explicit arguments :
!        --------------------
!           YDGEOMETRY : input model geometry
!           LDSPECTRAL : Use spectral data in input
!           LDPACK     : pack/unpack data before use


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
!        R. El Khatib  *METEO-FRANCE*
!        Original : 31-Jul-2012 from PRESPFPOS

!     Modifications.
!     --------------
!        J Hague  : Sep-2013  optional YDSP added
!        K. Yessad (July 2014): Move some variables.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El khatib 16-May-2014 Optimization of in-line/off-line post-processing reproducibility
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS

!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOMMDDH      , ONLY : TMDDH
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LSPRT, LELAM
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       ,INTENT(IN) :: YDGEOMETRY
TYPE(TMDDH)          ,INTENT(INOUT):: YDMDDH
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(SPECTRAL_FIELD) ,INTENT(IN) :: YDSPEC
TYPE(TGMV) ,INTENT(INOUT) :: YDGMV
TYPE(TGFL) ,INTENT(INOUT) :: YDGFL
LOGICAL, INTENT(IN) :: LDSPECTRAL
LOGICAL, INTENT(IN) :: LDPACK

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL
TYPE(SPECTRAL_FIELD) :: YLSPEC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "transinv_mdl.intfb.h"
#include "etransinv_mdl.intfb.h"
#include "prespfpos.intfb.h"
#include "ctvtot.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREDYNFPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, NPROMA=>YDDIM%NPROMA)
!      -----------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

IF (LDSPECTRAL) THEN

  IF (LDPACK) THEN

    ! Work on a copy of the model spectral data
    CALL ALLOCATE_SPEC(YLSPEC,YDSPEC)
    YLSPEC = YDSPEC
    ! Pack/unpack spectral data
    CALL PRESPFPOS(YDGEOMETRY,YDGFL,YDML_GCONF,YLSPEC)
    ! Inverse transforms
    IF (LELAM) THEN
      CALL ETRANSINV_MDL(YDGEOMETRY,YDGMV,YDMDDH,YDML_GCONF,YLSPEC%VOR,YLSPEC%DIV,&
       & YLSPEC%UB,YLSPEC%VB,&
       & YLSPEC%SP,YLSPEC%HV,YLSPEC%GFL,&
       & YDGMV%GMV,YDGMV%GMVS,YDGFL%GFL,LDERR=.TRUE.)
    ELSE
      CALL TRANSINV_MDL(YDGEOMETRY,YDGMV,YDMDDH,YDML_GCONF,YLSPEC%VOR,YLSPEC%DIV,&
       & YLSPEC%SP,YLSPEC%HV,YLSPEC%GFL,&
       & YDGMV%GMV,YDGMV%GMVS,YDGFL%GFL,LDERR=.TRUE.,&
       & LDVOR=.TRUE.,LDFSCOMP=.FALSE.)
    ENDIF
    CALL DEALLOCATE_SPEC(YLSPEC)

  ELSE

    ! Inverse transforms from the native model data
    IF (LELAM) THEN
      CALL ETRANSINV_MDL(YDGEOMETRY,YDGMV,YDMDDH,YDML_GCONF,YDSPEC%VOR,YDSPEC%DIV,&
       & YDSPEC%UB,YDSPEC%VB,&
       & YDSPEC%SP,YDSPEC%HV,YDSPEC%GFL,&
       & YDGMV%GMV,YDGMV%GMVS,YDGFL%GFL,LDERR=.TRUE.)
    ELSE
      CALL TRANSINV_MDL(YDGEOMETRY,YDGMV,YDMDDH,YDML_GCONF,YDSPEC%VOR,YDSPEC%DIV,&
       & YDSPEC%SP,YDSPEC%HV,YDSPEC%GFL,&
       & YDGMV%GMV,YDGMV%GMVS,YDGFL%GFL,LDERR=.TRUE.,&
       & LDVOR=.TRUE.,LDFSCOMP=.FALSE.)
    ENDIF

  ENDIF

ENDIF

IF (LSPRT) THEN
! Convert Tv into T if (lsprt)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL CTVTOT(YDGEOMETRY,YDML_GCONF%YGFL,1,ICEND,YDGMV%GMV(1,1,YDGMV%YT0%MT,IBL),YDGFL%GFL(1,1,1,IBL))
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREDYNFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE PREDYNFPOS
