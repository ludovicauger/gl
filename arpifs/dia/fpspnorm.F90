SUBROUTINE FPSPNORM(PSPEC,KFLDLOC,KFLDG,KOUTPROC,KSETV,KLOC,PAVEG)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPECG   ,NSPEC2   ,NUMP
USE YOMMP    , ONLY : MYPROC
USE YOMCT0   , ONLY : LELAM

#ifdef DOC

!**** *FPSPNORM*  - COMPUTE SPECTRAL NORMS - FULLPOS

!     PURPOSE.
!     --------
!        To compute the spectral norms of the vertically post-processed fields 
!        and send the results to the processor in charge of outputs.

!**   INTERFACE.
!     ----------
!       *CALL* *FPSPNORM*

!        EXPLICIT ARGUMENTS
!        ------------------
!          PSPEC   : Spectral array
!          KFLDLOC : Local number of fields
!          KFLDG   : Global number of fields
!          KOUTPROC: processor to receive the global norms
!          PAVEG   : global norms of the fields
!          KSETV   : V-set each global field belongs to
!          KLOC    : local adress for each global field

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-02-03 R. El Khatib from WRSFPDM
!        Modified : 00-01-10 D. Dent : add parameter KFLSUR
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     --------------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KFLDLOC, KFLDG, KOUTPROC
INTEGER_M, INTENT(IN)  :: KSETV(KFLDG), KLOC(KFLDG)
REAL_B,    INTENT(IN)  :: PSPEC(KFLDLOC,NSPEC2)
REAL_B,    INTENT(OUT) :: PAVEG(KFLDG)


!     ZSNAL  : local  spectrum at constant n
!     ZSMAL  : local  spectrum at constant m
!     ZSMAG  : global spectrum at constant m
!     ZMET   : Metric
!     ZAVE   : average of all norms
!     ISMAX  : zonal truncation

REAL_B :: ZMET(NSPECG), ZAVE
REAL_B :: ZSNAL(KFLDLOC,NUMP), ZSMAL(KFLDLOC,NUMP)
REAL_B, ALLOCATABLE :: ZSMAG(:,:), ZMETDER(:), ZMETKE(:)
LOGICAL LLKE, LLNWAVE
INTEGER_M :: ISMAX

!     ------------------------------------------------------------------

!*    1. PREPARATIONS
!        ------------

LLNWAVE=.FALSE.
ALLOCATE(ZMETDER(NSPECG))
ALLOCATE(ZMETKE (NSPECG))
IF (LELAM) THEN
  CALL SUEMETRIC(ISMAX,ZMET,ZMETDER,ZMETKE)
ELSE
  CALL SUMETRIC(ISMAX,ZMET,ZMETDER,ZMETKE)
ENDIF
DEALLOCATE(ZMETDER)
DEALLOCATE(ZMETKE)
ALLOCATE(ZSMAG(KFLDG,0:ISMAX))

!*    2. COMPUTE SPECTRAL NORMS
!        ----------------------

CALL SPNORMBL(PSPEC,ZSNAL,ZSMAL,KFLDLOC,ZMET,KFLDLOC,KFLDLOC,LLNWAVE)
CALL COMMSPNORM1(KFLDLOC,KFLDG,ZSMAL,ZSMAG,ISMAX,KOUTPROC,KSETV,KLOC)
IF (MYPROC == KOUTPROC) THEN
  LLKE=.FALSE.
  CALL SPNORMAVE(ISMAX,ZSMAG,KFLDG,KFLDG,LLKE,PAVEG,ZAVE)
ENDIF

DEALLOCATE(ZSMAG)

RETURN
END SUBROUTINE FPSPNORM
