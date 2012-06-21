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




      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM
      USE YOMVRTL  , ONLY : L131TL

      IMPLICIT LOGICAL (L)
      REAL ZVAZX(NVADIM)
!     ------------------------------------------------------------------

!*    1.    PRINT.
!           ------

      WRITE(UNIT=NULOUT,FMT='('' START JC COMPUTATIONS '')')
!     ------------------------------------------------------------------

!*    2.    Read trajectory.
!           ----------------


      CALL STEPO('BE0000000')
!     ------------------------------------------------------------------

!*    3.    Swap gradient and trajectory.
!           -----------------------------

      IF(L131TL) THEN

!*    building of Xb + dX in SP5 before swaping.

!     save gradient SP3 locally.
        CALL CAININ(NVADIM,ZVAZX)
!     read dX in SP3
        CALL STEPO('J00000000')
!     add Xb + dX in SP5
        CALL ADD3TO5
!     restore SP3
        CALL CAIN(NVADIM,ZVAZX)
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
