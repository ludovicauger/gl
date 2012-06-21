SUBROUTINE SUELGES

!      SUELGES - Allocate arrays used in computation of first
!                guess constraint - LELAM case

!     Purpose: Allocate background-related arrays for Jb and for Canari OI.
!     -------

!     Interface: called from SU0YOMB
!     ---------

!     Author: M. SIROKA (GMAP/EXT) after SUALGES
!     ------

!     Modifications:
!     -------------
!     M. Siroka        98/05/12  - Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LSIMOB
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSPEC2
USE YOMJG    , ONLY : SHUM     ,BFACT

IMPLICIT NONE

!     ------------------------------------------------------------------
!     1. Allocate arrays for variational background constraint Jb
!        --------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SUELGES',0,ZHOOK_HANDLE)
IF( (ABS(NCONF)/100 == 1.AND..NOT.LSIMOB).OR.NCONF/100 == 6&
   & .OR.NCONF/100 == 8 )  THEN  

!         1.1 Definition of the balance constraint

  ALLOCATE(SHUM(NFLEVG,3*NFLEVG+1,0:NSMAX))
  ALLOCATE(BFACT(NSPEC2))
  WRITE(NULOUT,9990) 'SHUM     ',SIZE(SHUM),SHAPE(SHUM)
  WRITE(NULOUT,9990) 'BFACT   ',SIZE(BFACT),SHAPE(BFACT)

ENDIF

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUELGES',1,ZHOOK_HANDLE)
END SUBROUTINE SUELGES

