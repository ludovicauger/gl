SUBROUTINE SC2CGAPTC(LDRCOEF,LDIORC &
                    &,LDRETC,LDWRTC,LDRETCFOU,LDWRTCFOU &
                    &,KRAB3C,KRAB4C,KRAB6C,KRAB3N,KRAB4N,KRAB6N &
                    &,KRAT1C,KRAT2C,KRAT3C,KRAT4C,KRAT5C &
                    &,KRAT1N,KRAT2N,KRAT3N,KRAT4N,KRAT5N &
                    &,KCOR,KAC &
                    &,KFIELDS)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG, NUNDEFLD, NGTC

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
!          INPUT:
!           LDRCOEF    - write out and read the g.p. radiation coefs in file.
!           LDIORC     - write out and read the g.p. radiation coefs in-core.
!           LDRETC     - read the spectral radiation coefs in file.
!           LDWRTC     - write the spectral radiation coefs in file.
!           LDRETCFOU  - read the Fourier radiation coefs in file.
!           LDWRTCFOU  - write the Fourier radiation coefs in file.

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
!       Called by SCAN2M(SM/DM/AD/TL)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP)

!     Modifications.
!     --------------
!        Original : 96-09-03
!        Modified 99-07-08 by K. YESSAD:
!         - setup pointers first to 1 like in 'suslb' to avoid
!           uninitialised values.
!         - enter in this routine the tests on L(RE/WR)TC(FOU) which
!           were previously in scan2m(sm/dm/ad/tl).
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

! INPUT:
LOGICAL,INTENT(IN) :: LDRCOEF,LDIORC,LDRETC,LDWRTC,LDRETCFOU,LDWRTCFOU

! OUTPUT:
INTEGER_M,INTENT(OUT) :: KRAB3C,KRAB4C,KRAB6C,KRAB3N,KRAB4N,KRAB6N
INTEGER_M,INTENT(OUT) :: KRAT1C,KRAT2C,KRAT3C,KRAT4C,KRAT5C
INTEGER_M,INTENT(OUT) :: KRAT1N,KRAT2N,KRAT3N,KRAT4N,KRAT5N
INTEGER_M,INTENT(OUT) :: KCOR,KAC,KFIELDS

! LOCAL INTEGER SCALARS
INTEGER_M :: IPTR

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY SET POINTERS TO 1 TO AVOID UNINITIALIZED VALUES.
!              ------------------------------------------------------------

KRAB3C=NUNDEFLD
KRAB4C=NUNDEFLD
KRAB6C=NUNDEFLD
KRAB3N=NUNDEFLD
KRAB4N=NUNDEFLD
KRAB6N=NUNDEFLD
KRAT1C=NUNDEFLD
KRAT2C=NUNDEFLD
KRAT3C=NUNDEFLD
KRAT4C=NUNDEFLD
KRAT5C=NUNDEFLD
KRAT1N=NUNDEFLD
KRAT2N=NUNDEFLD
KRAT3N=NUNDEFLD
KRAT4N=NUNDEFLD
KRAT5N=NUNDEFLD
KCOR  =NUNDEFLD
KAC   =NUNDEFLD
KFIELDS=0

IPTR=1

!     ------------------------------------------------------------------

!*       1.    FULL LEVELS (LAYERS) COEFFICIENTS.
!              ----------------------------------

IF (LDRETC.OR.LDWRTC.OR.LDRETCFOU.OR.LDWRTCFOU.OR.LDRCOEF.OR.LDIORC) THEN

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

ENDIF

!     ------------------------------------------------------------------

!*       2.    HALF LEVELS (INTERLAYERS) COEFFICIENTS.
!              ---------------------------------------

IF (LDRETC.OR.LDWRTC.OR.LDRETCFOU.OR.LDWRTCFOU.OR.LDRCOEF.OR.LDIORC) THEN

!     2.01  Transmission coefficients matrix for thermal radiation
!           for clear sky on interlayers (code 'AC').

  KAC=IPTR
  IPTR=IPTR+(NFLEVG+1)*(NFLEVG+1)

ENDIF

!     ------------------------------------------------------------------

!*       3.    DEFINITE VALUE OF 'KFIELDS'.
!              ----------------------------

KFIELDS=IPTR-1

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2CGAPTC
