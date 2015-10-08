SUBROUTINE CHAVARIN(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDVAZX,YD_BG,YD_TRAJEC,YDVARBC,YD_JB_STRUCT)

!**** *CHAVARIN*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVARIN*

!        INPUT: YDVAZX

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!           CVAR2IN

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------
!      Y.Tremolet   05-08-02 Use control_vector.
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
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCNTVAR
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
TYPE(TRAJ_TYPE), INTENT(IN) :: YD_BG
TYPE(TRAJ_TYPE), INTENT(IN) :: YD_TRAJEC
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cain.intfb.h"
#include "cvar2in.intfb.h"
#include "addbgs.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHAVARIN',0,ZHOOK_HANDLE)

IF     (NCNTVAR == 1)THEN
  CALL CAIN(YDGEOMETRY,YDGFL,YDVAZX,YDVARBC)
ELSEIF (NCNTVAR == 2)THEN
  CALL CVAR2IN(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDVAZX,YD_BG,YD_TRAJEC,YDVARBC,YD_JB_STRUCT)

!     1.    Convert X into X+Xb : add background
!           -------------------------------------

  CALL GSTATS(1844,0)
  IF (YD_JB_STRUCT%JB_DATA%LSUBBG) CALL ADDBGS(YDGEOMETRY,YDGMV,YDMTRAJ%YRGMV5,YDGFL, YD_BG, YD_JB_STRUCT)
  CALL GSTATS(1844,1)

ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARIN')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHAVARIN',1,ZHOOK_HANDLE)
END SUBROUTINE CHAVARIN
