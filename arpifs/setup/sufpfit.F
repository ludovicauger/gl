      SUBROUTINE SUFPFIT(CDCONF,LDFIT2,LDFIT3)


      USE YOMFPC   , ONLY : CFPFMT   ,LFIT2D   ,LFITP    ,LFITH    ,
     &            LFITT    ,LFITV    ,LFITS

#ifdef DOC

!**** *SUFPFIT*  - INITIALIZE SPECTRAL FIT OPTION FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        Initialise for each scan the logical switches to decide if spectral
!        fields should be fitted or not

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPFIT*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF: configuration of work                     (input)
!        LDFIT2: .TRUE. to fit the 2D fields
!        LDFIT3: .TRUE. to fit the 3D fields

!        IMPLICIT ARGUMENTS
!        --------------------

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
!        Modified : 96-02-07 R. El Khatib (remove unuseful fit in internal conf. 'M')
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDCONF
!     ------------------------------------------------------------------

!*       1.    SCAN FOR EACH LEVEL TYPE
!              ------------------------

      IF     (CDCONF.EQ.'B') THEN
!        Post-processing on P levels :
        LDFIT3=LFITP
        LDFIT2=LFIT2D
      ELSEIF (CDCONF.EQ.'H') THEN
!        Post-processing on H levels :
        IF (CFPFMT.EQ.'MODEL') THEN
!           Vertical post-processing only :
          LDFIT3=LFITH
          LDFIT2=LFIT2D
        ELSE
!           Horizontal post-processing first :
          LDFIT3=.FALSE.
          LDFIT2=.FALSE.
        ENDIF
      ELSEIF (CDCONF.EQ.'V') THEN
!        Post-processing on PV levels :
        LDFIT3=LFITV
        LDFIT2=LFIT2D
      ELSEIF (CDCONF.EQ.'T') THEN
!        Post-processing on TH levels :
        LDFIT3=LFITT
        LDFIT2=LFIT2D
      ELSEIF (CDCONF.EQ.'M') THEN
!        Internal configuration 
        LDFIT3=.FALSE.
        LDFIT2=.FALSE.
      ELSEIF (CDCONF.EQ.'S') THEN
!        Post-processing on eta levels :
        IF (CFPFMT.EQ.'MODEL') THEN
!           Vertical post-processing only :
          LDFIT3=LFITS
          LDFIT2=LFIT2D
        ELSE
!           Horizontal post-processing first :
          LDFIT3=.FALSE.
          LDFIT2=.FALSE.
        ENDIF
      ELSE
        CALL ABOR1 ('SUFPFIT INTERNAL ERROR')
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUFPFIT
