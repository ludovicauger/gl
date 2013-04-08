SUBROUTINE SUALMP2

!**** *SUALMP2 * - Routine to allocate space for some distributed memory arrays

!     Purpose.
!     --------
!           Allocate space for MYLATS, MYNVMO, and MYMS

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,DR_HOOK
USE YOMCT0   , ONLY : NPRINTLEV, LALLOPR    
USE YOMDIM   , ONLY : NDGSAL, NDGENL
USE YOMDIMV  , ONLY : NFLEVL
USE YOMMP    , ONLY : MYLEVS, MYLATS, NGLOBALINDEX, NGLOBALPROC, NLOCALINDEX, NGLOBALAT
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT, NGPTOTG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IU
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALMP2',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ALLOCATE(MYLEVS(NFLEVL))
IF(LLP)WRITE(IU,9) 'MYLEVS   ',SIZE(MYLEVS   ),SHAPE(MYLEVS   )
ALLOCATE(MYLATS(NDGSAL:NDGENL))
IF(LLP)WRITE(IU,9) 'MYLATS   ',SIZE(MYLATS   ),SHAPE(MYLATS   )

ALLOCATE(NGLOBALINDEX(NGPTOT))
IF(LLP)WRITE(IU,9) 'NGLOBALIND',SIZE(NGLOBALINDEX),SHAPE(NGLOBALINDEX)
ALLOCATE(NGLOBALAT(NGPTOT))
IF(LLP)WRITE(IU,9) 'NGLOBALAT',SIZE(NGLOBALAT),SHAPE(NGLOBALAT)
ALLOCATE(NGLOBALPROC(NGPTOTG))
IF(LLP)WRITE(IU,9) 'NGLOBALPRO',SIZE(NGLOBALPROC),SHAPE(NGLOBALPROC)
ALLOCATE(NLOCALINDEX(NGPTOTG))
IF(LLP)WRITE(IU,9) 'NLOCALINDE',SIZE(NLOCALINDEX),SHAPE(NLOCALINDEX)

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUALMP2',1,ZHOOK_HANDLE)
END SUBROUTINE SUALMP2
