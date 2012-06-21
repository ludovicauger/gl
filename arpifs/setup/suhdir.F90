SUBROUTINE SUHDIR(KNSMAX,KNDLON,PSTRET,PRNLGINC) 

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM    ,NOPGMR

USE YOMDYN   , ONLY : LNEWHD   ,RRDXTAU  ,RDAMPDIV ,&
 & HDIRVOR  ,HDIRDIV  ,HDIRT    ,HDIRQ    ,HDIRO3   ,&
 & HDIRPD   ,HDIRVD   ,HDIRSV   ,HDIRSP   ,&
 & HDURVOR  ,HDURDIV  ,HDURT    ,HDURQ    ,HDURO3   ,&
 & HDURPD   ,HDURVD   ,HDURSV   ,HDURSP   ,&
 & HDFRVOR  ,HDFRDIV  ,HDFRT    ,HDFRQ    ,HDFRO3   ,&
 & HDFRPD   ,HDFRVD   ,HDFRSV   ,HDFRSP  

USE YOMCST   , ONLY : RA       ,RPI

USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUHDIR*  - horizontal diffusion coefficients
!                 (computation from NAMELIST global parameters)

!     Purpose.
!     --------
!           Computes value of horizontal diffusion
!           coefficients (HDIR*, HDUR*) from NAMELIST
!           parameters (LNEWHD,RRDXTAU,RDAMPDIV) and
!           configuration parameters (NSMAX, NDLON,...)

!**   Interface.
!     ----------
!        *CALL* *SUHDIR( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!           KNSMAX:   - Truncation.
!           KNDLON:   - Maximal number of longitudes.
!           PSTRET:   - Stretching coefficient.
!           PRNLGINC: - Increment to get non-linear grid.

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
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

! * INPUT DUMMY INTEGER SCALARS:
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNDLON 
REAL(KIND=JPRB)                  :: PSTRET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRNLGINC 
! * INPUT DUMMY REAL SCALARS:
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHDIRDIV, ZHDIRVOR, ZHDURDIV, ZHDURVOR, ZDELX

LOGICAL :: LLHDU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!        1. FOR ECMWF:
!           COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

!        1.1: HD coefficients for ECMWF (unstretched geometry).

IF (LHOOK) CALL DR_HOOK('SUHDIR',0,ZHOOK_HANDLE)
IF (LECMWF) THEN
  IF (LNEWHD) THEN
    ZDELX=2.0_JPRB*RPI*RA/REAL(KNDLON,JPRB)
    ZHDIRVOR=ZDELX/RRDXTAU
  ELSE
    IF(KNSMAX >= 799) THEN
      ZHDIRVOR=1200._JPRB
    ELSEIF(KNSMAX >= 511) THEN
      ZHDIRVOR=1800._JPRB
    ELSEIF(KNSMAX >= 319) THEN
      ZHDIRVOR=2100._JPRB
    ELSEIF(KNSMAX >= 255) THEN
      ZHDIRVOR=2500._JPRB
    ELSEIF(KNSMAX >= 213) THEN
      ZHDIRVOR=2700._JPRB
    ELSEIF(KNSMAX >= 159) THEN
      ZHDIRVOR=5400._JPRB
    ELSEIF(KNSMAX >= 106) THEN
      ZHDIRVOR=12570._JPRB
    ELSEIF(KNSMAX >= 95) THEN
      ZHDIRVOR=15000._JPRB
    ELSEIF(KNSMAX >= 63) THEN
      ZHDIRVOR=27000._JPRB
    ELSEIF(KNSMAX >= 42) THEN
      ZHDIRVOR=54000._JPRB
    ELSEIF(KNSMAX >= 21) THEN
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
  HDIRSV  = ZHDIRVOR 

  HDIRSP  = 0.0_JPRB 
  HDIRO3  = 0.0_JPRB 
  HDIRPD  = 0.0_JPRB 
  HDIRVD  = 0.0_JPRB 

  HDURVOR=0._JPRB
  HDURDIV=0._JPRB
  HDURT  =0._JPRB
  HDURQ  =0._JPRB
  HDURO3 =0._JPRB
  HDURPD =0._JPRB
  HDURVD =0._JPRB
  HDURSV =0._JPRB
  HDURSP =0._JPRB

!ENDIF
ELSE

!     ------------------------------------------------------------------

!        2. FOR METEO-FRANCE:
!           COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

!        2.1: calculation of ZDELX: horizontal grid-point mesh size.

  IF (LELAM) THEN
    ZDELX=SQRT(EDELX*EDELX+EDELY*EDELY)
    LLHDU=.FALSE.
  ELSE
    ZDELX=2.0_JPRB*RPI*RA/REAL(KNDLON,JPRB)
    LLHDU=(NOPGMR == 2)
  ENDIF

!        2.2: horizontal diffusion coefficients for unstretched geometry.

  IF (.NOT.LLHDU) THEN
    ZHDURDIV=0._JPRB
    ZHDIRDIV=ZDELX*((1.0_JPRB+0.5_JPRB*PRNLGINC)**2.5_JPRB)/RRDXTAU
  ENDIF

!        2.3: horizontal diffusion coefficients for stretched geometry.

  IF (LLHDU) THEN
    ZHDIRDIV=0._JPRB
    ZHDURDIV=ZDELX*((1.0_JPRB+0.5_JPRB*PRNLGINC)**2.5_JPRB)/RRDXTAU
  ENDIF

  ZHDIRDIV = REAL(NINT(ZHDIRDIV),JPRB)
  ZHDIRVOR = ZHDIRDIV * RDAMPDIV
  ZHDIRVOR = REAL(NINT(ZHDIRVOR),JPRB)

  ZHDURDIV = REAL(NINT(ZHDURDIV),JPRB)
  ZHDURVOR = ZHDURDIV * RDAMPDIV
  ZHDURVOR = REAL(NINT(ZHDURVOR),JPRB)

!        2.4: transfer to module HD coefficients.

  HDIRDIV = ZHDIRDIV
  HDIRVOR = ZHDIRVOR
  HDIRT   = ZHDIRVOR
  HDIRQ   = ZHDIRVOR
  HDIRO3  = ZHDIRVOR
  HDIRSV  = ZHDIRVOR
  HDIRPD  = ZHDIRVOR
  HDIRVD  = ZHDIRDIV 
  HDIRSP  = 0._JPRB

  HDURDIV = ZHDURDIV
  HDURVOR = ZHDURVOR
  HDURT   = ZHDURVOR
  HDURQ   = ZHDURVOR
  HDURO3  = ZHDURVOR
  HDURSV  = ZHDURVOR
  HDURPD  = ZHDURVOR
  HDURVD  = ZHDURDIV 
  HDURSP  = 0._JPRB

!     ------------------------------------------------------------------

!        3. FOR SAFETY: SET HDFR** TO ZERO
!        ----------------------------------------------------

  HDFRVOR=0._JPRB
  HDFRDIV=0._JPRB
  HDFRT  =0._JPRB
  HDFRQ  =0._JPRB
  HDFRO3 =0._JPRB
  HDFRSV =0._JPRB
  HDFRPD =0._JPRB
  HDFRVD =0._JPRB
  HDFRSP =0._JPRB

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDIR',1,ZHOOK_HANDLE)
END SUBROUTINE SUHDIR

