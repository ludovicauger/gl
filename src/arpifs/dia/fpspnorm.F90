SUBROUTINE FPSPNORM(PSPEC,KFLDLOC,KFLDG,KOUTPROC,KSETV,KLOC,PAVEG)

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
!          PSPEC   : Spectral array                                 (in)
!          KFLDLOC : Local number of fields                         (in)
!          KFLDG   : Global number of fields                        (in)
!          KOUTPROC: processor to receive the global norms          (in)
!          KSETV   : V-set each global field belongs to             (in)
!          KLOC    : local adress for each global field             (in)
!          PAVEG   : global norms of the fields                     (in)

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
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 99-02-03 R. El Khatib from WRSFPDM

!     MODIFICATIONS.
!     --------------
!     R. El Khatib: 02-21-20 Fullpos B-level distribution + remove IO scheme
!        M.Hamrud : 01-Oct-2003 CY28 Cleaning
!     J. Cedelnik : 26-Feb-2008 Bugfix
!     K. Yessad   : Sept 2010 : simplify modularisation, + cleanings.
!     --------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSPECG   ,NSPEC2   ,NUMP
USE YOMMP    , ONLY : MYPROC
USE YOMCT0   , ONLY : LELAM

!     --------------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDLOC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPEC(KFLDLOC,NSPEC2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOUTPROC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSETV(KFLDG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOC(KFLDG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAVEG(KFLDG) 

!     --------------------------------------------------------------------------
!     ZSNAL  : local  spectrum at constant n
!     ZSMAL  : local  spectrum at constant m
!     ZSMAG  : global spectrum at constant m
!     ZMET   : Metric
!     ZAVE   : average of all norms
!     INSMAX : zonal truncation
REAL(KIND=JPRB) :: ZMET(NSPECG), ZAVE, ZDUM
REAL(KIND=JPRB) :: ZSNAL(KFLDLOC,NUMP), ZSMAL(KFLDLOC,NUMP)
REAL(KIND=JPRB), ALLOCATABLE :: ZSMAG(:,:), ZMETDER(:), ZMETKE(:)
LOGICAL :: LLKE, LLNWAVE
INTEGER(KIND=JPIM) :: INSMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     --------------------------------------------------------------------------

#include "commspnorm1.intfb.h"
#include "spnormave.intfb.h"
#include "spnormbm.intfb.h"
#include "suemetric.intfb.h"
#include "sumetric.intfb.h"

!     --------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPSPNORM',0,ZHOOK_HANDLE)
!     --------------------------------------------------------------------------

!*    1. PREPARATIONS
!        ------------

LLNWAVE=.FALSE.
ALLOCATE(ZMETDER(NSPECG))
ALLOCATE(ZMETKE (NSPECG))
IF (LELAM) THEN
  CALL SUEMETRIC(INSMAX,ZMET,ZMETDER,ZMETKE)
ELSE
  CALL SUMETRIC(INSMAX,ZMET,ZMETDER,ZMETKE)
ENDIF
DEALLOCATE(ZMETDER)
DEALLOCATE(ZMETKE)
ALLOCATE(ZSMAG(KFLDG,0:INSMAX))

!*    2. COMPUTE SPECTRAL NORMS
!        ----------------------

CALL SPNORMBM(PSPEC,ZSNAL,ZSMAL,KFLDLOC,ZMET,KFLDLOC,KFLDLOC,LLNWAVE)
CALL COMMSPNORM1(KFLDLOC,KFLDG,ZSMAL,ZSMAG,INSMAX,KOUTPROC,KSETV,KLOC)
IF (MYPROC == KOUTPROC) THEN
  LLKE=.FALSE.
  CALL SPNORMAVE(INSMAX,ZSMAG,KFLDG,KFLDG,LLKE,PAVEG,ZAVE)
ELSE
  ! so that PAVEG is never Nan - not to cause trouble in wrsfp
  PAVEG(:)=HUGE(ZDUM)
ENDIF

DEALLOCATE(ZSMAG)

!     --------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPSPNORM',1,ZHOOK_HANDLE)
END SUBROUTINE FPSPNORM
