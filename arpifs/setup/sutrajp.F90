SUBROUTINE SUTRAJP

!**** *SUTRAJP*   - Set-up parameters for adjoint of physics

!     Purpose.
!     --------

!        Set-up physical parametrizations to be activated in
!        the tangent-linear and adjoints versions of the IFS
!        and options related to the management of the
!        trajectory at t-dt


!**   Interface.
!     ----------
!        *CALL* *SUTRAJP*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMIOP, YOPHNC, YOMSIMPHL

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
!        J.-F. Mahfouf

!     Modifications.
!     --------------
!        Original : 96-09-27
!        Modified : 97-05-07 M. Janiskova (set-up for Meteo-France
!                                          adjoint of physics)
!                 2000-01-20 M. Janiskova (set-up for ECMWF phys.
!                                          tendencies) 
!        Modified : 99-02-01 M. Charron (set-up for non-hydrostatic)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMIOP   , ONLY : LIOTRPH  ,LIOTRPT  ,NPCKFT95 ,NEXPBT95 ,&
            &NPCKFTS5 ,NEXPBTS5 ,NG3D95   ,NG3P95   ,NG3DT95 ,&
            &NG3PR95  ,NG3S95   ,NG2D95   ,&
            &NG2T95   ,NG2DSF5  ,NG2DS5
USE YOMIOPNH , ONLY : NG3NH95
USE YOMSIMPHL, ONLY : LTRAJPS  ,LTRAJPST ,LIOTRPS ,LIOTRPST


IMPLICIT NONE



!     ------------------------------------------------------------------

!*       1.    Set-default values for trajectory storage at t-dt
!              --------------------------------------------------


!*       1.1  Logicals (traj. on file or in-core)
!        ----------------------------------------

LIOTRPH = .FALSE.
LIOTRPT = .FALSE.

!*       1.2  Packing parameters
!        -----------------------

NPCKFT95 = 1
NEXPBT95 = 6

NPCKFTS5 = 1
NEXPBTS5 = 6

!     ------------------------------------------------------------------

!*       2.    Set-default values for the number of 3D/2D fields to store
!              ----------------------------------------------------------


NG3D95 = 9
NG3P95 = 2
NG3S95 = 3
NG2D95 = 11
NG2T95 = 5
NG2DS5 = 0

NG3DT95 = 12
NG3PR95 = 2

NG3NH95 = 9

NG3DT95 = 12
NG3PR95 = 2
NG2DSF5 = 0


IF (LTRAJPS.OR.LIOTRPS) THEN
  NG3D95 = 4
  NG3P95 = 0
  NG3S95 = 0
  NG2D95 = 1
  NG2DS5 = 3
ENDIF

IF (LTRAJPST.OR.LIOTRPST) THEN
  NG3DT95 = 5
  NG3PR95 = 24
  NG2DSF5 = 4
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUTRAJP
