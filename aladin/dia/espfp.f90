      SUBROUTINE ESPFP


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *ESPFP*  - SM/DM MONITOR FOR ESPFP IN ALADIN

!     PURPOSE.
!     --------
!        manage simply the calls to the shared or distributed memory
!     versions of ESPFP, which is useful for the ARPEGE routines

!**   INTERFACE.
!     ----------
!       *CALL* *ESPFP*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE ROUTINES ESPFPDM AND ESPFPSM

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        Meteo-France

!     AUTHOR.
!     -------
!        CLAUDE FISCHER *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-01-14
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*       1. MONITORING
!           ----------

      WRITE(NULOUT,
     &  FMT='(''ESPFP MONITOR ACTIVATED'')')

      IF (LMESSP) THEN
        CALL ESPFPDM
      ELSE
        CALL ESPFPSM
      ENDIF


      RETURN
      END SUBROUTINE ESPFP
