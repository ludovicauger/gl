      SUBROUTINE SUBFPOS


      USE YOMDYN   , ONLY : NDLNPR
      USE YOMFPC   , ONLY : LFPNHPD  ,LFPNHVD  ,LFPNHVW

#ifdef DOC

!**** *SUBFPOS*  - INITIALIZE FULL-POS (2nd part)

!     PURPOSE.
!     --------
!        INITIALIZE MODULE YOMFPF WHICH DESCRIBES THE SPECTRAL FILTER TO
!            BE APPLIED
!        INITIALIZE MODULE YOMFPOP WHICH CONTAINS POST-PROCESSING
!            FILE-HANDLING PARAMETERS
!        INITIALIZE MODULE YOMFPSC2/YOMFPSC2B WHICH CONTAINS THE CONTROL ARRAYS
!            FOR HORIZONTAL POST-PROCESSING ROWS
!        INITIALIZE MODULES YOMRFPDS, YOMWFPDS, YOMAFPDS, PTRFPB2 WHICH CONTAIN
!            RESPECTIVELY THE DESCRIPTORS OF BUFFERS/WORKFILE OF 
!            - CLIMATOLOGY & GEOMETRY
!            - WEIGHTS AND INDEXES
!            - INPUT FIELDS FOR APACHE
!            - AUXILARY FIELDS FOR HORIZONTAL POST-PROCESSING
!        INITIALIZE MODULE YOMFPIOS WHICH CONTAINS THE PARAMETERS FOR
!            IO SCHEME ON POST-PROCESSING BUFFERS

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
!        R. El Khatib 98-10-08 Reorganisation SUFPSC2/SUFPSC2B/SUFPIOS/SUFPTR2
!                              move suafpos into subfpos
!     ------------------------------------------------------------------
#endif

!*       1. INITIALIZE MODULE YOMFPF
!           ------------------------

      CALL SUFPF

!*       2. INITIALIZE MODULE YOMFPOP
!           -------------------------

      CALL SUFPOPH

!*       3. INITIALIZE MODULE YOMFPSC2
!           --------------------------

      CALL SUFPSC2

!*       4. INITIALIZE MODULES YOMRFPDS, YOMWFDS, YOMAFPDS, YOMFPTR2
!           --------------------------------------------------------

      CALL SURFPDS
      CALL SUWFPDS
      CALL SUAFPDS
      CALL SUFPTR2

!*       5. INITIALIZE MODULE YOMFPIOS & BUFFER CONTROL ARRAYS
!           --------------------------------------------------

      CALL SUFPIOS

!     Temporarily : 
      IF ((LFPNHPD.OR.LFPNHVD.OR.LFPNHVW).AND.(NDLNPR.NE.1)) THEN
        CALL ABOR1('POST-PROCESSING OF NH FIELDS NEEDS NDLNPR=1 !!')
      ENDIF

      RETURN
      END SUBROUTINE SUBFPOS
