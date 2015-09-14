SUBROUTINE CHAVARINAD(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDVAZG,YD_BG,YD_TRAJEC,YDVARBC,YD_JB_STRUCT)

!**** *CHAVARINAD*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVARINAD*

!        INPUT: YDVAZG and SPA3,SPA2 of YOMSP

!        OUTPUT: YDVAZG

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!           CVAR2INAD

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------
!      Y.Tremolet   05-08-02 Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MTRAJ_MOD  , ONLY : MTRAJ
USE YOMGFL     , ONLY : TGFL
USE YOMGMV     , ONLY : TGMV
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0 , ONLY: NCNTVAR
USE YOMTRAJ   ,ONLY : TRAJ_TYPE
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE CONTROL_VECTORS
USE YOMJG, ONLY : TYPE_JB_STRUCT

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
TYPE(TRAJ_TYPE),INTENT(IN) :: YD_BG
TYPE(TRAJ_TYPE),INTENT(IN) :: YD_TRAJEC
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cainad.intfb.h"
#include "cvar2inad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHAVARINAD',0,ZHOOK_HANDLE)

IF (NCNTVAR == 1) THEN
  CALL CAINAD(YDGEOMETRY,YDGFL,YDVAZG,YDVARBC)
ELSEIF (NCNTVAR == 2) THEN
  CALL CVAR2INAD(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDVAZG,YD_BG,YD_TRAJEC,YDVARBC,YD_JB_STRUCT)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARINAD')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHAVARINAD',1,ZHOOK_HANDLE)
END SUBROUTINE CHAVARINAD
