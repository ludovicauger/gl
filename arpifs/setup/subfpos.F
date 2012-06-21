      SUBROUTINE SUBFPOS


      USE YOMDYN   , ONLY : NDLNPR
      USE YOMFPC   , ONLY : LFPNHPD  ,LFPNHVD  ,LFPNHVW

#ifdef DOC

!**** *SUBFPOS*  - INITIALIZE FULL-POS (2nd part)

!     PURPOSE.
!     --------
!        INITIALIZE COMMON YOMFPF WHICH DESCRIBES THE SPECTRAL FILTER TO
!            BE APPLIED
!        INITIALIZE COMMON YOMFPOP WHICH CONTAINS POST-PROCESSING
!            FILE-HANDLING PARAMETERS
!        INITIALIZE COMMON YOMFPSC2 WHICH CONTAINS THE CONTROL ARRAYS
!            FOR HORIZONTAL POST-PROCESSING ROWS
!        INITIALIZE COMMON YOMFPIOS WHICH CONTAINS THE PARAMETERS FOR
!            IO SCHEME ON POST-PROCESSING BUFFERS
!        INITIALIZE START ADRESS OF EACH ROW WITHIN EVERY INPUT/OUTPUT
!            POST-PROCESSING BUFFER, AND COMMON YOMFPSC2B WHICH CONTAINS
!            THE CONTROL ARRAYS FOR HORIZONTAL POST-PROCESSING SUB-ROWS

!**   INTERFACE.
!     ----------
!       *CALL* *SUBFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!     ------------------------------------------------------------------
#endif

!*       1. INITIALIZE COMMON YOMFPF
!           ------------------------

      CALL SUFPF

!*       2. INITIALIZE COMMON YOMFPOP
!           -------------------------

      CALL SUFPOPH

!*       3. INITIALIZE COMMON YOMFPSC2
!           --------------------------

      CALL SUFPSC2

!*       4. INITIALIZE COMMON YOMFPIOS
!           --------------------------

      CALL SUFPIOS

!*       5. INITIALIZE START ADRESS OF ROWS AND YOMFPSC2B
!           ---------------------------------------------

      CALL SUFPSC2B

!     Temporarily : 
      IF ((LFPNHPD.OR.LFPNHVD.OR.LFPNHVW).AND.(NDLNPR.NE.1)) THEN
        CALL ABOR1('POST-PROCESSING OF NH FIELDS NEEDS NDLNPR=1 !!')
      ENDIF

      RETURN
      END SUBROUTINE SUBFPOS
