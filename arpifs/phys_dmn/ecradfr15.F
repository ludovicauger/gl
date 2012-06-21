      SUBROUTINE ECRADFR15


!**** *ECRADFR15*   - MODIFY FREQUENCY OF FULL-RADIATION COMPUTATIONS
!****                 FROZEN VERSION (CYCLE 15) OF ECRADFR

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *ECRADFR15* FROM *CNT4*
!              -------        ----

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOMDIM, YOMCT3, YOMRAD15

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
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 92-11-25 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NSMAX
      USE YOMCT3   , ONLY : NSTEP
      USE YOMRAD15 , ONLY : NRADFR15 ,NRADNFR15,NRADSFR15,LERAD6H15
      USE YOMDYN   , ONLY : TSTEP

      IMPLICIT LOGICAL(L)
!      ----------------------------------------------------------------

      IF (NSMAX.GE.63 .AND. LERAD6H15) THEN
        IF (NSTEP*TSTEP.LT.6.*3600.) THEN
          NRADFR15=NRADSFR15
        ELSE
          NRADFR15=NRADNFR15
        ENDIF
      ENDIF

      CALL UPDTIER15 ( NSTEP,NRADFR15,TSTEP )

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ECRADFR15
