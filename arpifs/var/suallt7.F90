SUBROUTINE SUALLT7(YDGEOMETRY,YDML_GCONF)

!**** *SUALLT7* - Allocate additional space for reference.

!     Purpose.
!     --------
!           Allocate space for the grid-point and spectral trajectory.

!**   Interface.
!     ----------
!        *CALL* *SUALLT7*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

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
!      Mats Hamrud and Philippe Courtier  *ECMWF* 92-07-10

!     Modifications.
!     --------------
!      Modified : 03-09-30 C. Fischer - introduce Aladin mean wind
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMLUN   , ONLY : NULOUT
USE YOMSPT7  , ONLY : SPA3T7, SPA2T7, SPA1T7

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUALLT7',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, &
  & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDDIMF=>YDML_GCONF%YRDIMF,YDRIP=>YDML_GCONF%YRRIP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP)
!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

WRITE(NULOUT,'('' SUALLT7 PRINTOUTS '')')

ALLOCATE(SPA3T7(NFLSUR,NSPEC2,NS3D,NSTART:NSTOP))
ALLOCATE(SPA2T7(NSPEC2,NS2D,NSTART:NSTOP))
IF(LELAM) THEN
  ALLOCATE(SPA1T7(NFLEVL,2,NSTART:NSTOP))
ELSE
  ALLOCATE(SPA1T7(1,2,NSTART:NSTOP))
ENDIF

WRITE(NULOUT,9990) 'SPA3T7   ',SIZE(SPA3T7   ),SHAPE(SPA3T7   )
WRITE(NULOUT,9990) 'SPA2T7   ',SIZE(SPA2T7   ),SHAPE(SPA2T7   )
WRITE(NULOUT,9990) 'SPA1T7   ',SIZE(SPA1T7   ),SHAPE(SPA1T7   )

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALLT7',1,ZHOOK_HANDLE)
END SUBROUTINE SUALLT7
