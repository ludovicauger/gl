SUBROUTINE ALLPGO

!**** *ALLPGO*  - DDH output : allocate space for pseudo-grib coding

!     Purpose.
!     --------
!     Allocate space for real and integer blocks for subsequent
!     pseudo grib coding and output of DDH data.

!**   Interface.
!     ----------
!        *CALL* *ALLPGO(..)*

!        Explicit arguments :     None
!        --------------------

!        Implicit arguments :      None.
!        --------------------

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
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LALLOPR
USE YOMPGO   , ONLY : NLENREA  ,NLENIND  ,NLENINT
USE YOMPGOM  , ONLY : REAPG    ,NINDPG   ,NINTPG
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

!     ------------------------------------------------------------------

!*       1.  ALLOCATE SPACE.
!            ---------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ALLPGO',0,ZHOOK_HANDLE)
ALLOCATE(REAPG (NLENREA))
ALLOCATE(NINDPG(NLENIND))
ALLOCATE(NINTPG(NLENINT))
IF (LALLOPR) THEN
  WRITE(NULOUT,9990) 'REAPG     ',SIZE(REAPG),SHAPE(REAPG)
  WRITE(NULOUT,9990) 'NINDPG    ',SIZE(NINDPG),SHAPE(NINDPG)
  WRITE(NULOUT,9990) 'NINTPG    ',SIZE(NINTPG),SHAPE(NINTPG)
ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ALLPGO',1,ZHOOK_HANDLE)
END SUBROUTINE ALLPGO
