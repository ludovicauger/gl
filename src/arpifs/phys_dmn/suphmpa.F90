SUBROUTINE SUPHMPA(YDGEOMETRY,KULOUT)

!**** *SUPHMPA*   - Initialize common meso_NH MODD_ used in physics for AROME

!     Purpose.
!     --------
!           Initialize MODD_PARAMETERS, MODD_CST, MODD_CONF,
!           MODD_RAIN_ICE_DESCR, MODD_RAIN_ICE_PARAM, MODD_BUDGET  
!           parameters used in meso_NH Physics and aladin/meso_NH physics
!           interface 

!**   Interface.
!     ----------
!        *CALL* *SUPHMPA(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY2

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation AROME 

!     Author.
!     -------
!       R. Zaaboul
!        Original : 28-Feb-2006

!     Modifications.
!     --------------
!           E. BAZILE : 01-09-2006 : Modified for LCVPPKF.
!        Y. Seity : 28-March-2007 Move chemistry setup under suphmse       
!        O.Riviere: 01/10/2008 removal of call to now obsolete aro_iniapft
!        S.Riette: 24 Aug 2011 add call to AROINI_NEB
!        Y.Seity: 9 Feb 2014 : add autoconversion setup (*CRIAUT*)
!        Y.Seity: 12 Nov  2014 : add test on NGFL_EZDIAG
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN, ONLY : TSTEP
USE YOMPARAR, ONLY : NSPLITR,NSV,LOWARM,LAROBU_ENABLE,NRR,CMICRO,CSEDIM,&
 &    CMF_UPDRAFT,XLINI,XALP_PERT,XABUO,XBENTR,XBDETR,XCMF,XENTR_MF, &
 &    XCRAD_MF,XENTR_DRY,XDETR_DRY,XDETR_LUP,XKCF_MF,XKRC_MF,&
 &    XTAUSIGMF,XPRES_UV,XFRAC_UP_MAX,XALPHA_MF,XSIGMA_MF,XA1,XB,XC,XBETA1,&
 &    XR,XLAMBDA,RCRIAUTI,RT0CRIAUTI,RCRIAUTC,LCRIAUTI,LOCND2,LKOGAN,&
 &    LMODICEDEP,RFRMIN

USE YOMARPHY, ONLY : LMICRO,LTURB,LKFBCONV,LMFSHAL,LMPA
USE YOMPHY, ONLY : LCVPPKF,LEDKF
USE YOMLDDH   , ONLY : LSDDH
USE YOMCT0 ,ONLY : LTWOTL
USE YEMGEO, ONLY : LMAP
USE YOMDIM    ,ONLY : NPROMA
USE YOMDIMV   ,ONLY : NFLEVG

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: KULOUT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM)   :: ILON
INTEGER(KIND=JPIM)   :: ILEV
INTEGER(KIND=JPIM)   :: ISV
INTEGER(KIND=JPIM)   :: IRR

REAL(KIND=JPRB) :: ZTSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-- Next five strings are kept in modules in MNH, not in AROME !!!
!   ( here they are hardcoded for use in AROINI_BUDGET )

CHARACTER (LEN=4)   :: CLUOUT     ! name of output listing
CHARACTER (LEN=4)   :: CLTURB     ! Kind of turbulence parameterization
CHARACTER (LEN=4)   :: CLTURBDIM  ! dimensionality of the turbulence scheme
CHARACTER (LEN=4)   :: CLRAD      ! Kind of radiation scheme
CHARACTER (LEN=4)   :: CLDCONV    ! Kind of deep convection scheme
CHARACTER (LEN=4)   :: CLSCONV    ! Kind of shallow convection scheme
CHARACTER (LEN=4)   :: CLCLOUD    ! Kind of microphysical scheme
CHARACTER (LEN=4)   :: CLMET_ADV_SCHEME ! type of advection scheme for meteorological scalar variables
CHARACTER (LEN=4)   :: CLSV_ADV_SCHEME  ! type of advection scheme for tracer scalar variables

LOGICAL :: LLNOTMAP
!     ------------------------------------------------------------------

#include "sucvmnh.intfb.h"
#include "aroini_cstmnh.h"
#include "aroini_micro.h"
#include "aro_subudget.h"
#include "aroini_budget.h"
#include "aroini_turb.h"
#include "abor1.intfb.h"
#include "aroini_mfshal.h"

IF (LHOOK) CALL DR_HOOK('SUPHMPA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(XDETR_LUP=>YRPARAR%XDETR_LUP, XCMF=>YRPARAR%XCMF, &
 & XBDETR=>YRPARAR%XBDETR, XLINI=>YRPARAR%XLINI, XABUO=>YRPARAR%XABUO, &
 & XLAMBDA=>YRPARAR%XLAMBDA, RT0CRIAUTI=>YRPARAR%RT0CRIAUTI, &
 & XKCF_MF=>YRPARAR%XKCF_MF, XALP_PERT=>YRPARAR%XALP_PERT, &
 & NSPLITR=>YRPARAR%NSPLITR, XSIGMA_MF=>YRPARAR%XSIGMA_MF, XA1=>YRPARAR%XA1, &
 & CMICRO=>YRPARAR%CMICRO, XENTR_DRY=>YRPARAR%XENTR_DRY, &
 & XENTR_MF=>YRPARAR%XENTR_MF, CSEDIM=>YRPARAR%CSEDIM, NSV=>YRPARAR%NSV, &
 & XFRAC_UP_MAX=>YRPARAR%XFRAC_UP_MAX, XB=>YRPARAR%XB, XC=>YRPARAR%XC, &
 & XTAUSIGMF=>YRPARAR%XTAUSIGMF, RCRIAUTC=>YRPARAR%RCRIAUTC, &
 & XDETR_DRY=>YRPARAR%XDETR_DRY, XR=>YRPARAR%XR, RCRIAUTI=>YRPARAR%RCRIAUTI, &
 & LOWARM=>YRPARAR%LOWARM, XBENTR=>YRPARAR%XBENTR, XBETA1=>YRPARAR%XBETA1, &
 & LAROBU_ENABLE=>YRPARAR%LAROBU_ENABLE, LCRIAUTI=>YRPARAR%LCRIAUTI, &
 & XKRC_MF=>YRPARAR%XKRC_MF, XALPHA_MF=>YRPARAR%XALPHA_MF, &
 & XPRES_UV=>YRPARAR%XPRES_UV, NRR=>YRPARAR%NRR, XCRAD_MF=>YRPARAR%XCRAD_MF, &
 & CMF_UPDRAFT=>YRPARAR%CMF_UPDRAFT, LHARATU=>YRPARAR%LHARATU, LOCND2=>YRPARAR%LOCND2, &
 & LMPA=>YRARPHY%LMPA, LKFBCONV=>YRARPHY%LKFBCONV, LMFSHAL=>YRARPHY%LMFSHAL, &
 & LMICRO=>YRARPHY%LMICRO, LTURB=>YRARPHY%LTURB, &
 & NPROMA=>YDDIM%NPROMA, &
 & LEDKF=>YRPHY%LEDKF, LCVPPKF=>YRPHY%LCVPPKF, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LSDDH=>YRLDDH%LSDDH, TSTEP=>YRRIP%TSTEP )
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!       1. Initialisation of MesoNH constantes

IF (LELAM) THEN
  LLNOTMAP=.NOT.YDGEOMETRY%YREGEO%LMAP
ELSE
  LLNOTMAP=.TRUE.
ENDIF
CALL AROINI_CSTMNH (KULOUT,LTWOTL,LLNOTMAP)

!       2. Initialisation for microphysics scheme

ZTSTEP=TSTEP
CALL AROINI_MICRO (KULOUT,ZTSTEP,LOWARM,LOCND2,CMICRO,NSPLITR,CSEDIM,LCRIAUTI,&
                   RCRIAUTI,RT0CRIAUTI,RCRIAUTC,RFRMIN)

!       3. Initialisation of Budget

ILON = NPROMA
ILEV = NFLEVG
ISV  = NSV
IRR  = NRR

IF (LMPA.AND.LSDDH) THEN
LAROBU_ENABLE=.TRUE.
CALL ARO_SUBUDGET(ILON,ILEV,ZTSTEP)
ENDIF
 
!! WARNING:
!!    Values of CLRAD,CLDCONV,CLTURB,CLTURBDIM, CLCLOUD
!!    are hard coded here. In MNH they are saved
!!    in modules.
 
CLUOUT     = 'AIBUO'
CLRAD      = 'NONE'
CLSCONV    = CMF_UPDRAFT
CLMET_ADV_SCHEME='XXXX'
CLSV_ADV_SCHEME='XXXX'

IF(LKFBCONV.OR.LCVPPKF) THEN
  CLDCONV    = 'KAFR'
ELSE
  CLDCONV    = 'NONE'
ENDIF
 
IF(LTURB) THEN
  CLTURB    = 'XXXX'
  CLTURBDIM = '1DIM'
ELSE
  CLTURB    = 'NONE'
  CLTURBDIM = 'NONE'
ENDIF
 
IF(LMICRO) THEN
  CLCLOUD = CMICRO
ELSE
  CLCLOUD = 'NONE'
ENDIF
 
IF (LMPA.AND.LSDDH) THEN
CALL AROINI_BUDGET(LAROBU_ENABLE,CLUOUT,KULOUT,ZTSTEP,ISV,IRR, &
                   & CLRAD,CLDCONV,CLSCONV,CLTURB,CLTURBDIM,   &
                   & CLCLOUD,CLMET_ADV_SCHEME, CLSV_ADV_SCHEME)


ENDIF


!       4. Initialisation of Turbulence scheme

CALL AROINI_TURB(XLINI,LHARATU)

!       5. Initialisation of Mass Flux Shallow convection scheme

IF(LMFSHAL.OR.LEDKF) CALL AROINI_MFSHAL(XALP_PERT,XABUO,XBENTR,XBDETR,XCMF,XENTR_MF,XCRAD_MF,XENTR_DRY,&
 &          XDETR_DRY,XDETR_LUP,XKCF_MF,XKRC_MF,XTAUSIGMF,XPRES_UV,XFRAC_UP_MAX,&
 &          XALPHA_MF,XSIGMA_MF,XA1,XB,XC,XBETA1,XR,XLAMBDA)

IF (LMFSHAL.AND.YGFL%NGFL_EZDIAG < 3) THEN
  CALL ABOR1 ("With LMFSHAL NGFL_EZDIAG should be >= 3 !")
ENDIF

!       6. Initialisation of Convection scheme

IF(LKFBCONV.OR.LCVPPKF) THEN
  CALL SUCVMNH(KULOUT)
ENDIF

!       7. Initialisation of nebulosity computation

CALL AROINI_NEB

! -----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUPHMPA',1,ZHOOK_HANDLE)
END SUBROUTINE SUPHMPA
