      SUBROUTINE SC2CGAPTC(KRAB3C,KRAB4C,KRAB6C,KRAB3N,KRAB4N,KRAB6N
     &                    ,KRAT1C,KRAT2C,KRAT3C,KRAT4C,KRAT5C
     &                    ,KRAT1N,KRAT2N,KRAT3N,KRAT4N,KRAT5N
     &                    ,KCOR,KAC
     &                    ,KFIELDS)


      USE YOMDIM   , ONLY : NFLEVG

#ifdef DOC

!**** *SC2CGAPTC* - Compute the pointers for the transmission coefficients 
!                   gridpoint arrays used in the simplified physics.

!     Purpose.  Compute the relative pointer adressess for the transmission
!     --------  coefficients gridpoint arrays used in the simplified 
!               physics arrays (implicit equivalencing).

!**   Interface.
!     ----------
!        *CALL* *SC2CGAPTC(...)

!        Explicit arguments : 
!        --------------------  
!          OUTPUT: 
!           KRAB3C  -  pointer to clear-sky parallel/diffuse reflectivity on 
!                      layers
!                      (equivalent coefficients from bottom to given layer).
!           KRAB4C  -  pointer to clear-sky diffuse transmissivity on layers
!                      (equivalent coefficients from bottom to given layer).
!           KRAB6C  -  pointer to clear-sky diffuse reflectivity on layers
!                      (equivalent coefficients from bottom to given layer).
!           KRAB3N  -  pointer to cloudy parallel/diffuse reflectivity on 
!                      layers
!                      (equivalent coefficients from bottom to given layer).
!           KRAB4N  -  pointer to cloudy diffuse transmissivity on layers
!                      (equivalent coefficients from bottom to given layer).
!           KRAB6N  -  pointer to cloudy diffuse reflectivity on layers
!                      (equivalent coefficients from bottom to given layer).
!           KRAT1C  -  pointer to clear-sky parallel transmissivity on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT2C  -  pointer to clear-sky parallel/diffuse transmissivity 
!                      on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT3C  -  pointer to clear-sky parallel/diffuse reflectivity 
!                      on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT4C  -  pointer to clear-sky diffuse transmissivity on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT5C  -  pointer to clear-sky diffuse reflectivity on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT1N  -  pointer to cloudy parallel transmissivity on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT2N  -  pointer to cloudy parallel/diffuse transmissivity 
!                      on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT3N  -  pointer to cloudy parallel/diffuse reflectivity on 
!                      layers
!                      (equivalent coefficients from top to given layer).
!           KRAT4N  -  pointer to cloudy diffuse transmissivity on layers
!                      (equivalent coefficients from top to given layer).
!           KRAT5N  -  pointer to cloudy diffuse reflectivity on layers
!                      (equivalent coefficients from top to given layer).
!           KCOR    -  pointer to correction for cloudiness for thermal 
!                      radiation on layers.
!           KAC     -  pointer to transmission coefficients matrix for 
!                      thermal radiation for clear sky on interlayers.
!           KFIELDS -  total number of fields.

!        Implicit arguments :
!        --------------------
!          INPUT:
!           * yomdim:
!             NFLEVG     - Number of layers.

!     Method.
!     -------

!     Externals.
!     ----------
!       None.
!       Called by SCAN2M (in cy14t4, will be called by FTINVH in cy15).

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP)

!     Modifications.
!     --------------
!        Original : 96-09-03
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     OUTPUT:
      INTEGER,INTENT(OUT) :: KRAB3C,KRAB4C,KRAB6C,KRAB3N,KRAB4N,KRAB6N
      INTEGER,INTENT(OUT) :: KRAT1C,KRAT2C,KRAT3C,KRAT4C,KRAT5C
      INTEGER,INTENT(OUT) :: KRAT1N,KRAT2N,KRAT3N,KRAT4N,KRAT5N
      INTEGER,INTENT(OUT) :: KCOR,KAC,KFIELDS


!     ------------------------------------------------------------------

!*       1.    FULL LEVELS (LAYERS) COEFFICIENTS.
!              ----------------------------------

      IPTR=1

!     1.01  Clear-sky parallel/diffuse reflectivity on layers (code 'RAB3C').
!           Equivalent coefficients from bottom to given layer.

      KRAB3C=IPTR
      IPTR=IPTR+NFLEVG

!     1.02  Clear-sky diffuse transmissivity on layers (code 'RAB4C').
!           Equivalent coefficients from bottom to given layer.

      KRAB4C=IPTR
      IPTR=IPTR+NFLEVG

!     1.03  Clear-sky diffuse reflectivity on layers (code 'RAB6C').
!           Equivalent coefficients from bottom to given layer.

      KRAB6C=IPTR
      IPTR=IPTR+NFLEVG

!     1.04  Cloudy parallel/diffuse reflectivity on layers (code 'RAB3N').
!           Equivalent coefficients from bottom to given layer.

      KRAB3N=IPTR
      IPTR=IPTR+NFLEVG

!     1.05  Cloudy diffuse transmissivity on layers (code 'RAB4N').
!           Equivalent coefficients from bottom to given layer.

      KRAB4N=IPTR
      IPTR=IPTR+NFLEVG

!     1.06  Cloudy diffuse reflectivity on layers (code 'RAB6N').
!           Equivalent coefficients from bottom to given layer.

      KRAB6N=IPTR
      IPTR=IPTR+NFLEVG

!     1.07  Clear-sky parallel transmissivity on layers (code 'RAT1C').
!           Equivalent coefficients from top to given layer.

      KRAT1C=IPTR
      IPTR=IPTR+NFLEVG

!     1.08  Clear-sky parallel/diffuse transmissivity on layers (code 'RAT2C').
!           Equivalent coefficients from top to given layer.

      KRAT2C=IPTR
      IPTR=IPTR+NFLEVG

!     1.09  Clear-sky parallel/diffuse reflectivity on layers (code 'RAT3C').
!           Equivalent coefficients from top to given layer.

      KRAT3C=IPTR
      IPTR=IPTR+NFLEVG

!     1.10  Clear-sky diffuse transmissivity on layers (code 'RAT4C').
!           Equivalent coefficients from top to given layer.

      KRAT4C=IPTR
      IPTR=IPTR+NFLEVG

!     1.11  Clear-sky diffuse reflectivity on layers (code 'RAT5C').
!           Equivalent coefficients from top to given layer.

      KRAT5C=IPTR
      IPTR=IPTR+NFLEVG

!     1.12  Cloudy parallel transmissivity on layers (code 'RAT1N').
!           Equivalent coefficients from top to given layer.

      KRAT1N=IPTR
      IPTR=IPTR+NFLEVG

!     1.13  Cloudy parallel/diffuse transmissivity on layers (code 'RAT2N').
!           Equivalent coefficients from top to given layer.

      KRAT2N=IPTR
      IPTR=IPTR+NFLEVG

!     1.14  Cloudy parallel/diffuse reflectivity on layers (code 'RAT3N').
!           Equivalent coefficients from top to given layer.

      KRAT3N=IPTR
      IPTR=IPTR+NFLEVG

!     1.15  Cloudy diffuse transmissivity on layers (code 'RAT4N').
!           Equivalent coefficients from top to given layer.

      KRAT4N=IPTR
      IPTR=IPTR+NFLEVG

!     1.16  Cloudy diffuse reflectivity on layers (code 'RAT5N').
!           Equivalent coefficients from top to given layer.

      KRAT5N=IPTR
      IPTR=IPTR+NFLEVG

!     1.17  Correction for cloudiness for thermal radiation on layers
!           (code 'COR').

      KCOR=IPTR
      IPTR=IPTR+NFLEVG

!     ------------------------------------------------------------------

!*       2.    HALF LEVELS (INTERLAYERS) COEFFICIENTS.
!              ---------------------------------------

!     2.01  Transmission coefficients matrix for thermal radiation
!           for clear sky on interlayers (code 'AC').

      KAC=IPTR
      IPTR=IPTR+(NFLEVG+1)*(NFLEVG+1)

      KFIELDS=IPTR-1

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2CGAPTC
