SUBROUTINE COSJC

!**** *COSJC*    - Controls JC term computation.

!     PURPOSE.
!     --------

!        Manage data flow and control of JC

!**   INTERFACE.
!     ----------

!        *CALL* *COSJC*

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           STEPO,SWAP53,JCCOMP,ADD5TO3

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------
!        M Hamrud    : 98-01-10 - Remove use of CAIN.. for temp. storing
!        G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory




#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2   ,NCPEC    ,NCPEC2   ,&
            &NS3D     ,NS2D     ,NFLSUR
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2
USE YOMLUN   , ONLY : NULOUT
USE YOMVRTL  , ONLY : L131TL
USE YOMCT3   , ONLY : NSTEP
USE TRAJECTORY, ONLY: LTRAJGP, GET_TRAJ_SPEC


IMPLICIT NONE

!    DUMMY REAL
REAL_B :: ZDUM(1,1)

REAL_B :: ZSPA3(NFLSUR,NSPEC2,NS3D),ZSPA2(NSPEC2,NS2D)
!     ------------------------------------------------------------------

!*    1.    PRINT.
!           ------

WRITE(UNIT=NULOUT,FMT='('' START JC COMPUTATIONS '')')
!     ------------------------------------------------------------------

!*    2.    Read trajectory.
!           ----------------

CALL GSTATS(15,0)
CALL GET_TRAJ_SPEC(SP5A3,SP5A2,ZDUM,NSTEP)
CALL GSTATS(15,1)
IF(.NOT.LTRAJGP) THEN
  CALL STEPO('0E0000000')
ENDIF
!     ------------------------------------------------------------------

!*    3.    Swap gradient and trajectory.
!           -----------------------------

IF(L131TL) THEN

!*    building of Xb + dX in SP5 before swaping.

!     save gradient SP3 locally.
  ZSPA3(:,:,:) = SPA3(:,:,:)
  ZSPA2(:,:) = SPA2(:,:)

!     read dX in SP3
  CALL STEPO('J00000000')

!     add Xb + dX in SP5

  CALL ADD3TO5
!     restore SP3
  SPA3(:,:,:) = ZSPA3(:,:,:)
  SPA2(:,:) = ZSPA2(:,:)
ENDIF
CALL SWAP53
!     ------------------------------------------------------------------

!*    4.    Evaluate JC and its gradient.
!           -----------------------------

CALL JCCOMP
!     ------------------------------------------------------------------

!*    5.    Combines the gradients.
!           -----------------------

CALL ADD5TO3
!     ------------------------------------------------------------------

!*    6.    PRINT.
!           ------

WRITE(UNIT=NULOUT,FMT='('' END JC COMPUTATIONS '')')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE COSJC


