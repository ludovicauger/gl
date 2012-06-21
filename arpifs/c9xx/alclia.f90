      SUBROUTINE ALCLIA

!     PURPOSE.
!     --------

!       This routine allocates space for *INCLIA*

!**   INTERFACE.
!     ----------

!     CALL ALCLIA

!     METHOD.
!     -------

!       The working space is shared and pointees are calculated.

!     EXTERNALS.
!     ----------


!     AUTHORS.
!     --------

!        M. DEQUE  1 FEB 91.
!     Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!     Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout



      USE YOMCT0   , ONLY : NPRINTLEV,LALLOPR
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NSEFRE
      USE YOMGEM   , ONLY : NBDYSZ
      USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV     ,XPDS

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

      ALLOCATE(XRNM(NSEFRE))
      ALLOCATE(XSNM(NSEFRE))
      ALLOCATE(XREV(NBDYSZ))
      ALLOCATE(XPDS(NBDYSZ))

      IF(LLP)WRITE(IU,9) 'XRNM      ',SIZE(XRNM     ),SHAPE(XRNM     )
      IF(LLP)WRITE(IU,9) 'XSNM      ',SIZE(XSNM     ),SHAPE(XSNM     )
      IF(LLP)WRITE(IU,9) 'XREV      ',SIZE(XREV     ),SHAPE(XREV     )
      IF(LLP)WRITE(IU,9) 'XPDS      ',SIZE(XPDS     ),SHAPE(XPDS     )

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE ALCLIA
