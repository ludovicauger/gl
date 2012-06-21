      SUBROUTINE SUCNTVVA

!**** *SUCNTVVA*  - Initialize the control variable - Variational analysis

!     Purpose.
!     --------
!           Initialize the control variable (first step of the descent).

!**   Interface.
!     ----------
!        *CALL* *SUCNTVVA

!        Explicit arguments :   None.
!        --------------------

!        Implicit arguments :   Common YOMCVA
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        SUVAZX - INITALISE CONTROL VARIABLE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-27
!        MODIFIED BY D. VASILJEVIC : 90-11-15
!        MODIFIED BY W. HECKLEY    : 91-02-20
!        MODIFIED BY W. HECKLEY    : 91-09-30 Use CHAVAR
!        MODIFIED BY R. RANDRIAMAMPIANINA : 97-05 3DVAR ALADIN
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LELAM
      USE YOMVAR   , ONLY : NUPTRA
      USE YOMCVA   , ONLY : NVADIM   ,VAZX

      IMPLICIT LOGICAL(L)


!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUE.
!              ------------------

      CALL SUVAZX(NULOUT)

      IF(NCONF.NE.131.OR.NUPTRA.EQ.0) THEN
        CALL CHAVAR
        IF (LELAM) THEN
          CALL ECAININ(NVADIM,VAZX)
        ELSE
          CALL CAININ(NVADIM,VAZX)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUCNTVVA
