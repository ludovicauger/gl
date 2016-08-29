SUBROUTINE SUVDF

!     ------------------------------------------------------------------

!**   *SUVDF* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOEVDF*

!     A.C.M. BELJAARS         E.C.M.W.F.       2/11/89

!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOEVDF*

!     INTERFACE.
!     ----------

!     CALL *SUVDF* FROM *SUPHEC*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     NONE.

!     REFERENCE.
!     ----------

!     MODIFICATIONS
!     -------------
!     J.-J. MORCRETTE         E.C.M.W.F.      91/07/14
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A. Beljaars      Jan-2014 Inclusion of WDS numerics
!        P. Bechtold      Dec-2014 Inclusion of namelist call
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB
USE YOMHOOK,  ONLY : LHOOK,   DR_HOOK

USE YOEVDF,   ONLY : RLAM, RKAP, RVDIFTS, REPDU2, RENTR, RPAR1,&
                    &LWDS, REPS1WDS, REPS2WDS ,RETAWDS, NSUBST
USE YOMDYNCORE,ONLY: RPLRG
USE YOMLUN,   ONLY : NULOUT, NULNAM

IMPLICIT NONE

REAL(KIND=JPRB) :: ZC1,ZC2,ZP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "namvdf.nam.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

!*         1.     SET FIRST SET OF CONSTANTS
!                 --------------------------

IF (LHOOK) CALL DR_HOOK('SUVDF',0,ZHOOK_HANDLE)

RLAM   =150._JPRB/RPLRG
RKAP   =0.4_JPRB

!     ------------------------------------------------------------------

!*         2.      SET OTHER CONSTANTS
!                  -------------------

REPDU2 =(0.1_JPRB)**2

!     ENTRAINMENT PARAMETRIZATION

RENTR=0.20_JPRB
RPAR1=0.6_JPRB

!     ------------------------------------------------------------------

!*         3.      NUMERICS CONSTANTS
!                  -------------------
LWDS=.FALSE.       ! .T. for Wood, Diamantakis and Staniforth
RVDIFTS=1.5_JPRB   ! Overimplicitness constant in case LWDS=.F.

ZP=1.0_JPRB        ! P-constant controls WDS time integration
ZC1=SQRT(2._JPRB)
ZC2=1._JPRB+1._JPRB/ZC1
REPS1WDS=ZC2*(ZP+1._JPRB/ZC1+SQRT(ZP*(ZC1-1._JPRB)+0.5_JPRB))
REPS2WDS=ZC2*(ZP+1._JPRB/ZC1-SQRT(ZP*(ZC1-1._JPRB)+0.5_JPRB))
RETAWDS =ZC2*(1._JPRB+ZP)


! Set number of substeps for vertical diffusion
NSUBST=2

CALL POSNAM(NULNAM,'NAMVDF')
READ(NULNAM,NAMVDF)

IF (LWDS) THEN     
  NSUBST=1
ENDIF

WRITE(NULOUT,*)'SUVDF: LWDS=',LWDS,' NSUBST=',NSUBST,' RVDIFTS=',RVDIFTS,' RLAM=',RLAM

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVDF',1,ZHOOK_HANDLE)
END SUBROUTINE SUVDF
