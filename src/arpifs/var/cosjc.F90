SUBROUTINE COSJC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)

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

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      J.N.THEPAUT and P.COURTIER   *ECMWF* (before 1998)

!     MODIFICATIONS.
!     --------------
!      G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      B.Chapnik     22-sep-2008 introduction of LELAM case
!      K.Yessad      sep 2010    organigramme simplification + cleanings
!      F. Vana        5-Dec-2013 arguments update for GET_TRAJ_SPEC
!      A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!      O. Marsden   August 2016  Removed use of SPA3

!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMSP5   , ONLY : SPA5
USE YOMLUN   , ONLY : NULOUT
USE YOMVRTL  , ONLY : L131TL
USE YOMCT3   , ONLY : NSTEP
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE YOMTRAJ  , ONLY : TRAJEC
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS, ONLY : CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to STEPO
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL

REAL(KIND=JPRB) :: ZSPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS3D), &
 &                 ZSPA2(YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS2D),ZSPA1(YDGEOMETRY%YRDIMV%NFLEVL,2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "add3to5.intfb.h"
#include "add5to3.intfb.h"
#include "stepo.intfb.h"
#include "swap53.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COSJC',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR)
!     ------------------------------------------------------------------

!*    1.    PRINT.
!           ------

WRITE(UNIT=NULOUT,FMT='('' START JC COMPUTATIONS '')')
!     ------------------------------------------------------------------

!*    2.    Read trajectory.
!           ----------------

CALL GSTATS(15,0)
CALL GET_TRAJ_SPEC(YDGEOMETRY,YDDIMF,TRAJEC(NSTEP),YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,SPA5,NSTEP)
CALL GSTATS(15,1)
IF(.NOT.LTRAJGP) THEN
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0E0000000')
ENDIF
!     ------------------------------------------------------------------

!*    3.    Swap gradient and trajectory.
!           -----------------------------

IF(L131TL) THEN

  !*    building of Xb + dX in SP5 before swaping.

  !     save gradient SP3 locally.
  ZSPA3(:,:,:) = YDFIELDS%YRSPEC%SP3D(:,:,:)  !! was SPA3
  ZSPA2(:,:) = YDFIELDS%YRSPEC%SP2D(:,:)
  IF (LELAM) ZSPA1(:,:) = YDFIELDS%YRSPEC%SP1D(:,:)

  !     read dX in SP3
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'J00000000')

  !     add Xb + dX in SP5
  CALL ADD3TO5(YDMP,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)

  !     restore SP3
  YDFIELDS%YRSPEC%SP3D(:,:,:) = ZSPA3(:,:,:)  !! was SPA3
  YDFIELDS%YRSPEC%SP2D(:,:) = ZSPA2(:,:)
  IF (LELAM) YDFIELDS%YRSPEC%SP1D(:,:) = ZSPA1(:,:)

ENDIF
CALL SWAP53(YDGEOMETRY,YDDIMF,YDFIELDS%YRSPEC)
!     ------------------------------------------------------------------

!*    4.    Combines the gradients.
!           -----------------------

CALL ADD5TO3(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL%YRML_GCONF)
!     ------------------------------------------------------------------

!*    5.    PRINT.
!           ------

WRITE(UNIT=NULOUT,FMT='('' END JC COMPUTATIONS '')')

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COSJC',1,ZHOOK_HANDLE)
END SUBROUTINE COSJC

