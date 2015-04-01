SUBROUTINE SUALMP2

!**** *SUALMP2 * - Routine to allocate space for some distributed memory arrays

!     Purpose.
!     --------
!           Allocate space for MYLEVS, MYLATS

!**   Interface.
!     ----------
!        *CALL* *SUALMP2*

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
!      MPP Group *ECMWF*
!      Original : 95-10-01

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMP    , ONLY : YRMP
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : YRGEM

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IU
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALMP2',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, &
 & NDGENL=>YRDIM%NDGENL, NDGSAL=>YRDIM%NDGSAL, &
 & NGPTOTG=>YRGEM%NGPTOTG, NGPTOT=>YRGEM%NGPTOT)
!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ALLOCATE(YRMP%MYLEVS(NFLEVL))
IF(LLP)WRITE(IU,9) 'MYLEVS   ',SIZE(YRMP%MYLEVS   ),SHAPE(YRMP%MYLEVS   )
ALLOCATE(YRMP%MYLATS(NDGSAL:NDGENL))
IF(LLP)WRITE(IU,9) 'MYLATS   ',SIZE(YRMP%MYLATS   ),SHAPE(YRMP%MYLATS   )

ALLOCATE(YRMP%NGLOBALINDEX(NGPTOT))
IF(LLP)WRITE(IU,9) 'NGLOBALIND',SIZE(YRMP%NGLOBALINDEX),SHAPE(YRMP%NGLOBALINDEX)
ALLOCATE(YRMP%NGLOBALAT(NGPTOT))
IF(LLP)WRITE(IU,9) 'NGLOBALAT',SIZE(YRMP%NGLOBALAT),SHAPE(YRMP%NGLOBALAT)
ALLOCATE(YRMP%NGLOBALPROC(NGPTOTG))
IF(LLP)WRITE(IU,9) 'NGLOBALPRO',SIZE(YRMP%NGLOBALPROC),SHAPE(YRMP%NGLOBALPROC)
ALLOCATE(YRMP%NLOCALINDEX(NGPTOTG))
IF(LLP)WRITE(IU,9) 'NLOCALINDE',SIZE(YRMP%NLOCALINDEX),SHAPE(YRMP%NLOCALINDEX)

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALMP2',1,ZHOOK_HANDLE)
END SUBROUTINE SUALMP2
