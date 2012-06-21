      SUBROUTINE ECRADFR


!**** *ECRADFR*   - MODIFY FREQUENCY OF FULL-RADIATION COMPUTATIONS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *ECRADFR* FROM *CNT4*
!              -------        ----

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOMDIM, YOMCT3, YOERAD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-11-25
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NSMAX
      USE YOMCT3   , ONLY : NSTEP
      USE YOERAD   , ONLY : NRADFR   ,NRADNFR  ,NRADSFR  ,LERAD6H
      USE YOMDYN   , ONLY : TSTEP

      IMPLICIT LOGICAL(L)
!      ----------------------------------------------------------------

      IF (NSMAX.GE.63 .AND. LERAD6H) THEN
        IF (NSTEP*TSTEP.LT.6.*3600.) THEN
          NRADFR=NRADSFR
        ELSE
          NRADFR=NRADNFR
        ENDIF
      ENDIF

      CALL UPDTIER ( NSTEP,NRADFR,TSTEP )

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ECRADFR
