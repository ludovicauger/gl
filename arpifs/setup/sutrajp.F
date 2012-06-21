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

!     ------------------------------------------------------------------

      USE YOMIOP   , ONLY : LIOTRPH  ,NPCKFT95 ,NEXPBT95 ,NPCKFTS5 ,
     &            NEXPBTS5 ,NG3D95   ,NG3P95   ,NG3S95   ,NG2D95   ,
     &            NG2DS5
      USE YOPHNC   , ONLY : LETRAJP
      USE YOMSIMPHL, ONLY : LTRAJPS  ,LIOTRPS

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!*       1.    Set-default values for trajectory storage at t-dt
!              --------------------------------------------------


!*       1.1  Logicals (traj. on file or in-core)
!        ----------------------------------------

      LETRAJP = .FALSE.
      LIOTRPH = .FALSE.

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
      NG3S95 = 2
      NG2D95 = 15
      NG2DS5 = 0

      IF (LTRAJPS.OR.LIOTRPS) THEN
        NG3D95 = 4
        NG3P95 = 0
        NG3S95 = 0
        NG2D95 = 1
        NG2DS5 = 3 
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUTRAJP
