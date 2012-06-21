      SUBROUTINE SUFPCONF(KSCAN,CDVFP,CDHFP,CDLFP,CDWFP,CDFMT)

#ifdef DOC

!**** *SUFPCONF*  - INITIALIZE FULL-POS CONFIGURATION LETTERS FOR STEPO

!     PURPOSE.
!     --------
!        Initialise for each scan the configuration letters for vertical
!        post-processing, horizontal post-processing and for IOPACK.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPCONF*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KSCAN : Scan index                                (input)
!        CDVFP : Configuration for vertical post-processing
!        CDHFP : Configuration for horizontal post-processing
!        CDLFP : Configuration for lagged post-processing
!        CDWFP : Configuration for IOPACK
!        CDFMT: Output format : no horizontal interpolations if CDFMT='MODEL'

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!           NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        R. El Khatib 98-08-14 Simplify scan controls
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDVFP,CDHFP,CDLFP,CDWFP
      CHARACTER*5 CDFMT
!     ------------------------------------------------------------------

!*       1.    SCAN FOR EACH LEVEL TYPE
!              ------------------------

      IF     (KSCAN.EQ.0) THEN
!        Internal scan on model levels   :
        CDVFP='M'
        CDHFP='A'
        CDLFP='0'
        CDWFP='Z'
      ELSEIF (KSCAN.EQ.1) THEN
!        Post-processing on P levels :
        CDVFP='B'
        IF (CDFMT.EQ.'MODEL') THEN
          CDHFP='0'
        ELSE
          CDHFP='A'
        ENDIF
        CDLFP='0'
        CDWFP='E'
      ELSEIF (KSCAN.EQ.2) THEN
!        Post-processing on H levels :
        IF (CDFMT.EQ.'MODEL') THEN
          CDVFP='H'
          CDHFP='0'
          CDLFP='0'
        ELSE
          CDVFP='M'
          CDHFP='Z'
          CDLFP='L'
        ENDIF
        CDWFP='U'
      ELSEIF (KSCAN.EQ.3) THEN
!        Post-processing on PV levels :
        CDVFP='V'
        IF (CDFMT.EQ.'MODEL') THEN
          CDHFP='0'
        ELSE
          CDHFP='A'
        ENDIF
        CDLFP='0'
        CDWFP='Y'
      ELSEIF (KSCAN.EQ.4) THEN
!        Post-processing on TH levels :
        CDVFP='T'
        IF (CDFMT.EQ.'MODEL') THEN
          CDHFP='0'
        ELSE
          CDHFP='A'
        ENDIF
        CDLFP='0'
        CDWFP='M'
      ELSEIF (KSCAN.EQ.5) THEN
!        Post-processing on model levels :
        IF (CDFMT.EQ.'MODEL') THEN
          CDVFP='S'
          CDHFP='0'
          CDLFP='0'
        ELSE
          CDVFP='M'
          CDHFP='E'
          CDLFP='Y'
        ENDIF
        CDWFP='Z'
      ELSE
        CALL ABOR1 ('UNKNOWN VERTICAL LEVEL TYPE OF POST-PROCESSING !')
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUFPCONF
