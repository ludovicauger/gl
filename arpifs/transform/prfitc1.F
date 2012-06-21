      SUBROUTINE PRFITC1(KM
     &      ,PSPRAB3C,PSPRAB4C,PSPRAB6C,PSPRAB3N,PSPRAB4N,PSPRAB6N
     &      ,PSPRAT1C,PSPRAT2C,PSPRAT3C,PSPRAT4C,PSPRAT5C
     &      ,PSPRAT1N,PSPRAT2N,PSPRAT3N,PSPRAT4N,PSPRAT5N
     &      ,PSPCOR,PSPAC,PIATC)

      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NFLPFLPSUR,NTCMAX   ,
     &            NTCPEC2  ,NLEITC1  ,NLEITC2
      USE YOMLAP   , ONLY : NLCMTC   ,NATCM0

#ifdef DOC

!**** *PRFITC1* - Prepare spectral fields for inverse Legendre transform.
!                 Fields treated here are transmission coefficients for
!                 simplified physics, stored in a (small) truncation NTCMAX.

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!        and put them in an order suitable for the inverse Legendre
!        tranforms. The ordering is from NTCMAX to KM for better conditioning.
!        Elements 1,2 and NLCMTC(KM)+1 are zeroed (not currently used).

!**   Interface.
!     ----------
!        *CALL* *PRFITC1(...)

!        Explicit arguments :
!        -------------------- 

!          INPUT:
!           KM         - zonal wavenumber.
!           PSPRAB3C   - Clear-sky parallel/diffuse reflectivity on layers.
!                        Equivalent coefficients from bottom to given layer.
!           PSPRAB4C   - Clear-sky diffuse transmissivity on layers.
!                        Equivalent coefficients from bottom to given layer.
!           PSPRAB6C   - Clear-sky diffuse reflectivity on layers.
!                        Equivalent coefficients from bottom to given layer.
!           PSPRAB3N   - Cloudy parallel/diffuse reflectivity on layers.
!                        Equivalent coefficients from bottom to given layer.
!           PSPRAB4N   - Cloudy diffuse transmissivity on layers.
!                        Equivalent coefficients from bottom to given layer.
!           PSPRAB6N   - Cloudy diffuse reflectivity on layers.
!                        Equivalent coefficients from bottom to given layer.           
!           PSPRAT1C   - Clear-sky parallel transmissivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT2C   - Clear-sky parallel/diffuse transmissivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT3C   - Clear-sky parallel/diffuse reflectivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT4C   - Clear-sky diffuse transmissivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT5C   - Clear-sky diffuse reflectivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT1N   - Cloudy parallel transmissivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT2N   - Cloudy parallel/diffuse transmissivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT3N   - Cloudy parallel/diffuse reflectivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT4N   - Cloudy diffuse transmissivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPRAT5N   - Cloudy diffuse reflectivity on layers.
!                        Equivalent coefficients from top to given layer.
!           PSPCOR     - Correction for cloudiness for thermal radiation 
!                        on layers.
!           PSPAC      - Transmission coefficients matrix for thermal 
!                        radiation for clear sky.

!          OUTPUT:
!           PIATC      - spectral components for transform.


!        Implicit arguments :
!        --------------------
!          INPUT:
!           * yomdim.h:
!             NFLEV      - number of layers.
!             NFLSUR     - overdimension for NFLEV.
!             NFLPFLPSUR - overdimension for (NFLEV+1)*(NFLEV+1)
!             NTCMAX     - (small) truncation.
!             NTCPEC2    - number of spectral coefficients corresponding
!                          to truncation NTCMAX.
!             NLEITC1    - first dimension of PIATC
!                          currently odd integer > or = NTCMAX+4.
!             NLEITC2    - second dimension of PIATC
!                          number of 2D fields to be transformed.
!           * yomlap.h:
!             NLCMTC     - Array of dimension (0:NTCMAX).
!                          NLCMTC(KM) is the number of spectral coefficients
!                          for zonal wave number 'KM' in truncation NTCMAX.
!             NATCM0     - Array of dimension (0:NTCMAX).
!                          NATCM0(KM) is the position in spectral arrays
!                          with truncation NTCMAX of the real part of the
!                          spectral coefficient (n=KM,m=KM).

!     Method.
!     -------

!     Externals.
!     ----------
!       Calls PRFITC1B.
!       Is called by LTINV.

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

      INTEGER,INTENT(IN) :: KM
      REAL,INTENT(IN) :: PSPRAB3C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAB4C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAB6C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAB3N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAB4N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAB6N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT1C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT2C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT3C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT4C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT5C(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT1N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT2N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT3N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT4N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPRAT5N(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPCOR(NFLSUR,NTCPEC2)
      REAL,INTENT(IN) :: PSPAC(NFLPFLPSUR,NTCPEC2)
!     OUTPUT:
      REAL,INTENT(OUT) :: PIATC(NLEITC1,NLEITC2)

!     Interface not yet done.

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS ON FULL LEVELS (LAYERS).
!              ------------------------------------------------------------

!     1.00  Preliminary initialisations.

      IDFLEV=2*NFLEVL
      IFIRST=1
      ILAST=NFLEVL
      ILASTSUR=NFLSUR

      IFIELD=1

!     1.01  Clear-sky parallel/diffuse reflectivity on layers (code 'RAB3C').
!           Equivalent coefficients from bottom to given layer.

      IRAB3C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAB3C,PIATC(1,IRAB3C))
      IFIELD=IFIELD+IDFLEV

!     1.02  Clear-sky diffuse transmissivity on layers (code 'RAB4C').
!           Equivalent coefficients from bottom to given layer.

      IRAB4C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAB4C,PIATC(1,IRAB4C))
      IFIELD=IFIELD+IDFLEV

!     1.03  Clear-sky diffuse reflectivity on layers (code 'RAB6C').
!           Equivalent coefficients from bottom to given layer.

      IRAB6C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAB6C,PIATC(1,IRAB6C))
      IFIELD=IFIELD+IDFLEV

!     1.04  Cloudy parallel/diffuse reflectivity on layers (code 'RAB3N').
!           Equivalent coefficients from bottom to given layer.

      IRAB3N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAB3N,PIATC(1,IRAB3N))
      IFIELD=IFIELD+IDFLEV

!     1.05  Cloudy diffuse transmissivity on layers (code 'RAB4N').
!           Equivalent coefficients from bottom to given layer.

      IRAB4N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAB4N,PIATC(1,IRAB4N))
      IFIELD=IFIELD+IDFLEV

!     1.06  Cloudy diffuse reflectivity on layers (code 'RAB6N').
!           Equivalent coefficients from bottom to given layer.

      IRAB6N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAB6N,PIATC(1,IRAB6N))
      IFIELD=IFIELD+IDFLEV

!     1.07  Clear-sky parallel transmissivity on layers (code 'RAT1C').
!           Equivalent coefficients from top to given layer.

      IRAT1C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT1C,PIATC(1,IRAT1C))
      IFIELD=IFIELD+IDFLEV

!     1.08  Clear-sky parallel/diffuse transmissivity on layers (code 'RAT2C').
!           Equivalent coefficients from top to given layer.

      IRAT2C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT2C,PIATC(1,IRAT2C))
      IFIELD=IFIELD+IDFLEV

!     1.09  Clear-sky parallel/diffuse reflectivity on layers (code 'RAT3C').
!           Equivalent coefficients from top to given layer.

      IRAT3C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT3C,PIATC(1,IRAT3C))
      IFIELD=IFIELD+IDFLEV

!     1.10  Clear-sky diffuse transmissivity on layers (code 'RAT4C').
!           Equivalent coefficients from top to given layer.

      IRAT4C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT4C,PIATC(1,IRAT4C))
      IFIELD=IFIELD+IDFLEV

!     1.11  Clear-sky diffuse reflectivity on layers (code 'RAT5C').
!           Equivalent coefficients from top to given layer.

      IRAT5C=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT5C,PIATC(1,IRAT5C))
      IFIELD=IFIELD+IDFLEV

!     1.12  Cloudy parallel transmissivity on layers (code 'RAT1N').
!           Equivalent coefficients from top to given layer.

      IRAT1N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT1N,PIATC(1,IRAT1N))
      IFIELD=IFIELD+IDFLEV

!     1.13  Cloudy parallel/diffuse transmissivity on layers (code 'RAT2N').
!           Equivalent coefficients from top to given layer.

      IRAT2N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT2N,PIATC(1,IRAT2N))
      IFIELD=IFIELD+IDFLEV

!     1.14  Cloudy parallel/diffuse reflectivity on layers (code 'RAT3N').
!           Equivalent coefficients from top to given layer.

      IRAT3N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT3N,PIATC(1,IRAT3N))
      IFIELD=IFIELD+IDFLEV

!     1.15  Cloudy diffuse transmissivity on layers (code 'RAT4N').
!           Equivalent coefficients from top to given layer.

      IRAT4N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT4N,PIATC(1,IRAT4N))
      IFIELD=IFIELD+IDFLEV

!     1.16  Cloudy diffuse reflectivity on layers (code 'RAT5N').
!           Equivalent coefficients from top to given layer.

      IRAT5N=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPRAT5N,PIATC(1,IRAT5N))
      IFIELD=IFIELD+IDFLEV

!     1.17  Correction for cloudiness for thermal radiation on layers 
!           (code 'COR').

      ICOR=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPCOR,PIATC(1,ICOR))
      IFIELD=IFIELD+IDFLEV

!     ------------------------------------------------------------------

!*       2.    EXTRACT FIELDS FROM SPECTRAL ARRAYS ON HALF LEVELS (INTERLAYERS).
!              -----------------------------------------------------------------

!     2.00  Preliminary initialisations.

      IDFLEV=2*(NFLEVL+1)*(NFLEVL+1)
      IFIRST=1
      ILAST=(NFLEVL+1)*(NFLEVL+1)
      ILASTSUR=NFLPFLPSUR

!     2.01  Transmission coefficients matrix for thermal radiation
!           for clear sky on interlayers (code 'AC').

      IAC=IFIELD
      CALL PRFITC1B(KM,NTCMAX,NTCPEC2,NLEITC1
     &             ,IFIRST,ILAST,ILASTSUR,NLCMTC
     &             ,NATCM0,PSPAC,PIATC(1,IAC))
      IFIELD=IFIELD+IDFLEV

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRFITC1
