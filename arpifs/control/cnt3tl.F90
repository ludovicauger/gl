SUBROUTINE CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDGOM5,YDODB)

!**** *CNT3TL*  - LEVEL 3 CONTROL ROUTINE OF THE MODEL

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CNT3TL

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
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulation 

!     ----------------------------------------------------------------------

USE TYPE_MODEL    , ONLY : MODEL
USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPRB
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMLUN        , ONLY : NULOUT
USE GFL_SUBS_MOD  , ONLY : DEACT_CLOUD_GFL
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE TOVSCV_MOD    , ONLY : TOVSCV
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD     , ONLY : DBASE

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)      ,INTENT(INOUT), OPTIONAL :: YDJOT
TYPE(CLASS_VARBC)   ,INTENT(INOUT), OPTIONAL :: YDVARBC
TYPE(TOVSCV)        ,INTENT(IN)   , OPTIONAL :: YDTCV5
TYPE(CLASS_SUPERGOM),INTENT(INOUT), OPTIONAL :: YDGOM, YDGOM5
TYPE(TOVSCV)        ,INTENT(IN)   , OPTIONAL :: YDTCV
CLASS(DBASE)        ,INTENT(INOUT), OPTIONAL :: YDODB

LOGICAL :: LLPHYLIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cnt4tl.intfb.h"
#include "csta.intfb.h"
#include "su3yom.intfb.h"

!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS, check and start.
!              --------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT3TL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDEPHLI=>YDMODEL%YRML_PHY_SLIN%YREPHLI)

ASSOCIATE(LPHYLIN=>YDEPHLI%LPHYLIN, &
 & LEPHYS=>YDEPHY%LEPHYS)
WRITE(UNIT=NULOUT,FMT='('' START CNT3TL'')')
CALL SU3YOM
IF (LEPHYS) THEN
  CALL DEACT_CLOUD_GFL(YDDIMV,YDMODEL)
ENDIF

!IF( YGFL%NUMGPFLDS>0 ) THEN
!  CALL ABOR1('ERROR CNT3TL - upper air GP fields not yet supported by TL model')
!ENDIF
CALL CSTA(YDGEOMETRY,YDFIELDS,YDMODEL)
LLPHYLIN=LPHYLIN
LPHYLIN=.TRUE.

!      -----------------------------------------------------------

!*       5.    INTEGRATION.
!              ------------

CALL CNT4TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDGOM5,YDODB)
!      -----------------------------------------------------------

LPHYLIN=LLPHYLIN
WRITE(UNIT=NULOUT,FMT='('' END CNT3TL'')')

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CNT3TL',1,ZHOOK_HANDLE)
END SUBROUTINE CNT3TL
