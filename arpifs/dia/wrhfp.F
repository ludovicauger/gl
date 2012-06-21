      SUBROUTINE WRHFP(CDCONF)


      USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *WRHFP*  - WRITE OUT THE HORIZONTALLY POST-PROCESSED FIELDS TO
!                ARPEGE/ALADIN FILES - SM/DM monitor

!     PURPOSE.
!     --------
!        Extract the post-processed fields, sort out the output points for
!        each domain, then write records on files.

!**   INTERFACE.
!     ----------
!       *CALL* *WRHFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work

!        IMPLICIT ARGUMENTS
!        --------------------
!         LMESSP key for message passing

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      WRHFPSM
!      WRHFPDM

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-07-07
!     ------------------------------------------------------------------
#endif

!     DUMMY:
      CHARACTER,INTENT(IN) :: CDCONF*1

!     ------------------------------------------------------------------

      IF (LMESSP) THEN
        CALL WRHFPDM(CDCONF)
      ELSE
        CALL WRHFPSM(CDCONF)
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRHFP
