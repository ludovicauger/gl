      SUBROUTINE UPDSPTC(KM,POATC1)

      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NFLPFLPSUR,NTCMAX   ,
     &            NTCPEC2  ,NLEDTC2  ,NLEDTC4
      USE YOMLAP   , ONLY : NATCM0   ,NLTCN
      USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,
     &            SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,
     &            SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,
     &            SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC

#ifdef DOC

!**** *UPDSPTC* - Update spectral arrays after direct Legendre transform
!                 Fields treated here are transmission coefficients for
!                 simplified physics, stored in a (small) truncation NTCMAX.

!     Purpose.
!     --------
!        To update the spectral arrays for a fixed zonal wave-number
!        from values in POATC1.

!**   Interface.
!     ----------
!        CALL UPDSPTC(...)

!        Explicit arguments :
!        --------------------
!          INPUT:
!           KM         - zonal wavenumber.
!           PIATC      - spectral components for transform.


!        Implicit arguments :
!        --------------------
!          INPUT:
!           * yomdim.h:
!             NFLEVL     - number of layers.
!             NFLSUR     - overdimension for NFLEVL.
!             NFLPFLPSUR - overdimension for (NFLEVL+1)*(NFLEVL+1)
!             NTCMAX     - (small) truncation.
!             NTCPEC2    - number of spectral coefficients corresponding
!                          to truncation NTCMAX.
!             NLEDTC4    - first dimension of POATC1
!                          currently odd integer > or = NTCMAX+3.
!             NLEDTC2    - second dimension of POATC1
!                          number of 2D fields to be transformed.
!           * yomlap.h:
!             NLTCN      - Array of dimension (-1:NTCMAX+2).
!                          NLTCN(JN) is currently equal to NTCMAX+2-JN.
!             NATCM0     - Array of dimension (0:NTCMAX).
!                          NATCM0(KM) is the position in spectral arrays
!                          with truncation NTCMAX of the real part of the
!                          spectral coefficient (n=KM,m=KM).
!          OUTPUT:
!           * yomsptc.h
!             SPRAB3C to SPCOR: arrays of dimension (NFLSUR,NTCPEC2).
!             SPRAB3C    - Clear-sky parallel/diffuse reflectivity on layers.
!                          Equivalent coefficients from bottom to given layer.
!             SPRAB4C    - Clear-sky diffuse transmissivity on layers.
!                          Equivalent coefficients from bottom to given layer.
!             SPRAB6C    - Clear-sky diffuse reflectivity on layers.
!                          Equivalent coefficients from bottom to given layer.
!             SPRAB3N    - Cloudy parallel/diffuse reflectivity on layers.
!                          Equivalent coefficients from bottom to given layer.
!             SPRAB4N    - Cloudy diffuse transmissivity on layers.
!                          Equivalent coefficients from bottom to given layer.
!             SPRAB6N    - Cloudy diffuse reflectivity on layers.
!                          Equivalent coefficients from bottom to given layer.
!             SPRAT1C    - Clear-sky parallel transmissivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT2C    - Clear-sky parallel/diffuse transmissivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT3C    - Clear-sky parallel/diffuse reflectivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT4C    - Clear-sky diffuse transmissivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT5C    - Clear-sky diffuse reflectivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT1N    - Cloudy parallel transmissivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT2N    - Cloudy parallel/diffuse transmissivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT3N    - Cloudy parallel/diffuse reflectivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT4N    - Cloudy diffuse transmissivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPRAT5N    - Cloudy diffuse reflectivity on layers.
!                          Equivalent coefficients from top to given layer.
!             SPCOR      - Correction for cloudiness for thermal radiation
!                          on layers.
!             SPAC       - Array of dimension (NFLPFLPSUR,NTCPEC2).
!                          Transmission coefficients matrix for thermal
!                          radiation for clear sky.

!     Method.
!     -------

!     Externals.
!     ----------
!       Calls UPDSPTCB.
!       Is called by LTDIR.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about spectral transforms.

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original : 96-08-28
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     INPUT:
      INTEGER,INTENT(IN) :: KM
      REAL,INTENT(IN) :: POATC1(NLEDTC4,NLEDTC2)

!     Interface not yet done.

!     ------------------------------------------------------------------

!*       1.    UPDATE FIELDS IN YOMSPTC: FIELDS ON FULL LEVELS.
!              ------------------------------------------------

!     1.00  Preliminary initialisations.

      IDFLEV=2*NFLEVL
      IFIRST=1
      ILAST=NFLEVL
      ILASTSUR=NFLSUR

      IFIELD=1

!     1.01  Clear-sky parallel/diffuse reflectivity on layers (code 'RAB3C').
!           Equivalent coefficients from bottom to given layer.

      IRAB3C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAB3C1),SPRAB3C)
      IFIELD=IFIELD+IDFLEV

!     1.02  Clear-sky diffuse transmissivity on layers (code 'RAB4C').
!           Equivalent coefficients from bottom to given layer.

      IRAB4C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAB4C1),SPRAB4C)
      IFIELD=IFIELD+IDFLEV

!     1.03  Clear-sky diffuse reflectivity on layers (code 'RAB6C').
!           Equivalent coefficients from bottom to given layer.

      IRAB6C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAB6C1),SPRAB6C)
      IFIELD=IFIELD+IDFLEV

!     1.04  Cloudy parallel/diffuse reflectivity on layers (code 'RAB3N').
!           Equivalent coefficients from bottom to given layer.

      IRAB3N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAB3N1),SPRAB3N)
      IFIELD=IFIELD+IDFLEV

!     1.05  Cloudy diffuse transmissivity on layers (code 'RAB4N').
!           Equivalent coefficients from bottom to given layer.

      IRAB4N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAB4N1),SPRAB4N)
      IFIELD=IFIELD+IDFLEV

!     1.06  Cloudy diffuse reflectivity on layers (code 'RAB6N').
!           Equivalent coefficients from bottom to given layer.

      IRAB6N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAB6N1),SPRAB6N)
      IFIELD=IFIELD+IDFLEV

!     1.07  Clear-sky parallel transmissivity on layers (code 'RAT1C').
!           Equivalent coefficients from top to given layer.

      IRAT1C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT1C1),SPRAT1C)
      IFIELD=IFIELD+IDFLEV

!     1.08  Clear-sky parallel/diffuse transmissivity on layers (code 'RAT2C').
!           Equivalent coefficients from top to given layer.

      IRAT2C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT2C1),SPRAT2C)
      IFIELD=IFIELD+IDFLEV

!     1.09  Clear-sky parallel/diffuse reflectivity on layers (code 'RAT3C').
!           Equivalent coefficients from top to given layer.

      IRAT3C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT3C1),SPRAT3C)
      IFIELD=IFIELD+IDFLEV

!     1.10  Clear-sky diffuse transmissivity on layers (code 'RAT4C').
!           Equivalent coefficients from top to given layer.

      IRAT4C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT4C1),SPRAT4C)
      IFIELD=IFIELD+IDFLEV

!     1.11  Clear-sky diffuse reflectivity on layers (code 'RAT5C').
!           Equivalent coefficients from top to given layer.

      IRAT5C1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT5C1),SPRAT5C)
      IFIELD=IFIELD+IDFLEV

!     1.12  Cloudy parallel transmissivity on layers (code 'RAT1N').
!           Equivalent coefficients from top to given layer.

      IRAT1N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT1N1),SPRAT1N)
      IFIELD=IFIELD+IDFLEV

!     1.13  Cloudy parallel/diffuse transmissivity on layers (code 'RAT2N').
!           Equivalent coefficients from top to given layer.

      IRAT2N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT2N1),SPRAT2N)
      IFIELD=IFIELD+IDFLEV

!     1.14  Cloudy parallel/diffuse reflectivity on layers (code 'RAT3N').
!           Equivalent coefficients from top to given layer.

      IRAT3N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT3N1),SPRAT3N)
      IFIELD=IFIELD+IDFLEV

!     1.15  Cloudy diffuse transmissivity on layers (code 'RAT4N').
!           Equivalent coefficients from top to given layer.

      IRAT4N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT4N1),SPRAT4N)
      IFIELD=IFIELD+IDFLEV

!     1.16  Cloudy diffuse reflectivity on layers (code 'RAT5N').
!           Equivalent coefficients from top to given layer.

      IRAT5N1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IRAT5N1),SPRAT5N)
      IFIELD=IFIELD+IDFLEV

!     1.17  Correction for cloudiness for thermal radiation on layers
!           (code 'COR').

      ICOR1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,ICOR1),SPCOR)
      IFIELD=IFIELD+IDFLEV

!     ------------------------------------------------------------------

!*       2.    UPDATE FIELDS IN YOMSPTC: FIELDS ON HALF LEVELS.
!              ------------------------------------------------

!     2.00  Preliminary initialisations.

      IDFLEV=2*(NFLEVL+1)*(NFLEVL+1)
      IFIRST=1
      ILAST=(NFLEVL+1)*(NFLEVL+1)
      ILASTSUR=NFLPFLPSUR

!     2.01  Transmission coefficients matrix for thermal radiation
!           for clear sky on interlayers (code 'AC').

      IAC1=IFIELD
      CALL UPDSPTCB(KM,NTCMAX,NTCMAX,NTCPEC2,NLEDTC4
     &                   ,IFIRST,ILAST,ILASTSUR,NLTCN
     &                   ,NATCM0,POATC1(1,IAC1),SPAC)
      IFIELD=IFIELD+IDFLEV

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSPTC
