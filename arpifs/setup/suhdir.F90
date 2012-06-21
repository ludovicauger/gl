SUBROUTINE SUHDIR

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM

USE YOMDYNA  , ONLY : LSLHD
USE YOMDYN   , ONLY : LNEWHD   ,RRDXTAU  ,RDAMPDIV ,RDAMPDIVS,&
 & RDAMPHDS ,&
 & HDIRVOR  ,HDIRDIV  ,HDIRT    ,HDIRQ    ,HDIRO3   ,&
 & HDIRPD   ,HDIRVD   ,HDIRSP   ,HDSRVOR  ,HDSRDIV
USE YOMGEM   , ONLY : RNLGINC
USE YOMDIM   , ONLY : NSMAX    ,NDLON

USE YOMCST   , ONLY : RA       ,RPI

USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUHDIR*  - horizontal diffusion coefficients
!                 (computation from NAMELIST global parameters)

!     Purpose.
!     --------
!           Computes value of horizontal diffusion
!           coefficients (HDIR*) from NAMELIST
!           parameters (LNEWHD,RRDXTAU,RDAMPDIV) and
!           configuration parameters (NSMAX, NDLON,...)
!           Remark for LELAM: the mapping factor is assumed to be
!            very close to 1 in the projection.

!**   Interface.
!     ----------
!        *CALL* *SUHDIR( ... )

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion scheme.

!     Externals.
!     ----------
!        none.
!        Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original: APRIL 1996.
!        M. SZCZECH (April 2000): horizontal diffusion for thermodynamic ozon.
!        K. YESSAD: update default values to make consistent with operational.
!        P. Benard: new HD set-up 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana and K. YESSAD (Dec 2003): rewriting the SLHD diffusion.
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHDIRDIV, ZHDIRVOR, ZHDSRDIV, ZHDSRVOR, ZDELX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDIR',0,ZHOOK_HANDLE)

IF (LECMWF) THEN

!     ------------------------------------------------------------------

!        1. FOR ECMWF:
!           COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

!        1.1: HD coefficients for ECMWF (unstretched geometry).

  IF (LNEWHD) THEN
    ZDELX=2.0_JPRB*RPI*RA/REAL(NDLON,JPRB)
    ZHDIRVOR=ZDELX/RRDXTAU
  ELSE
    IF(NSMAX >= 799) THEN
      ZHDIRVOR=1200._JPRB
    ELSEIF(NSMAX >= 511) THEN
      ZHDIRVOR=1800._JPRB
    ELSEIF(NSMAX >= 319) THEN
      ZHDIRVOR=2100._JPRB
    ELSEIF(NSMAX >= 255) THEN
      ZHDIRVOR=2500._JPRB
    ELSEIF(NSMAX >= 213) THEN
      ZHDIRVOR=2700._JPRB
    ELSEIF(NSMAX >= 159) THEN
      ZHDIRVOR=5400._JPRB
    ELSEIF(NSMAX >= 106) THEN
      ZHDIRVOR=12570._JPRB
    ELSEIF(NSMAX >= 95) THEN
      ZHDIRVOR=15000._JPRB
    ELSEIF(NSMAX >= 63) THEN
      ZHDIRVOR=27000._JPRB
    ELSEIF(NSMAX >= 42) THEN
      ZHDIRVOR=54000._JPRB
    ELSEIF(NSMAX >= 21) THEN
      ZHDIRVOR=108000._JPRB
    ELSE
      CALL ABOR1(' WRONG HORIZONTAL RESOLUTION')
    ENDIF
  ENDIF

  ZHDIRDIV = ZHDIRVOR / RDAMPDIV

  ZHDIRVOR = REAL(NINT(ZHDIRVOR),JPRB)
  ZHDIRDIV = REAL(NINT(ZHDIRDIV),JPRB)

!        1.2: transfer to module HD coefficients.

  HDIRDIV = ZHDIRDIV 
  HDIRVOR = ZHDIRVOR 
  HDIRT   = ZHDIRVOR 
  HDIRQ   = ZHDIRVOR 

  HDIRSP  = 0.0_JPRB 
  HDIRO3  = 0.0_JPRB 
  HDIRPD  = 0.0_JPRB 
  HDIRVD  = 0.0_JPRB 

  HDSRVOR = 0.0_JPRB
  HDSRDIV = 0.0_JPRB

ELSE

!     ------------------------------------------------------------------

!        2. FOR METEO-FRANCE:
!           COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

!        2.1: calculation of ZDELX: horizontal grid-point mesh size.

  IF (LELAM) THEN
    ZDELX=SQRT(0.5_JPRB*(EDELX*EDELX+EDELY*EDELY))
  ELSE
    ZDELX=2.0_JPRB*RPI*RA/REAL(NDLON,JPRB)
  ENDIF

!        2.2: horizontal diffusion coefficients.

  ZHDIRDIV=ZDELX*((1.0_JPRB+0.5_JPRB*RNLGINC)**2.5_JPRB)/RRDXTAU
  ZHDIRDIV = REAL(NINT(ZHDIRDIV),JPRB)

  ZHDIRVOR = ZHDIRDIV * RDAMPDIV
  ZHDIRVOR = REAL(NINT(ZHDIRVOR),JPRB)

  ZHDSRDIV = ZHDIRDIV * RDAMPHDS
  ZHDSRDIV = REAL(NINT(ZHDSRDIV),JPRB)

  ZHDSRVOR = ZHDSRDIV * RDAMPDIVS
  ZHDSRVOR = REAL(NINT(ZHDSRVOR),JPRB)

!        2.3: transfer to module HD coefficients.

  HDIRDIV = ZHDIRDIV
  HDIRVOR = ZHDIRVOR
  HDIRT   = ZHDIRVOR
  HDIRQ   = ZHDIRVOR
  HDIRO3  = ZHDIRVOR
  HDIRPD  = ZHDIRVOR
  HDIRVD  = ZHDIRDIV 
  HDIRSP  = 0._JPRB

  IF (LSLHD) THEN
    HDSRVOR = ZHDSRVOR
    HDSRDIV = ZHDSRDIV
  ELSE
    HDSRVOR = 0.0_JPRB
    HDSRDIV = 0.0_JPRB
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDIR',1,ZHOOK_HANDLE)
END SUBROUTINE SUHDIR

