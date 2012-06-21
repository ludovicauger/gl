      SUBROUTINE WRSFP(CDCONF)

      USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *WRSFP*  - WRITE OUT POST-PROCESSED DYNAMIC FIELDS TO ARPEGE/ALADIN FILE
!                SPECTRAL FIELDS ARE WRITTEN OUT AS SPECTRAL COEFFICIENTS ;
!                GRID-POINT FIELDS ARE WRITTEN OUT AS GRID-POINT FIELDS

!     PURPOSE.
!     --------
!        To copy the vertically post-processed fields from post-processing
!        spectral arrays or unfitted upper air array to output files

!**   INTERFACE.
!     ----------
!       *CALL* *WRSFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        WRSFPSM/DM

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-08-03 R. El Khatib
!     ------------------------------------------------------------------
#endif

      CHARACTER*1,INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

!*       1. MONITOR
!           -------

      IF (LMESSP) THEN
        CALL WRSFPDM(CDCONF)
      ELSE
        CALL WRSFPSM(CDCONF)
      ENDIF
 
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRSFP
