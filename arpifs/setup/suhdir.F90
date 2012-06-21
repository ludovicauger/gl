SUBROUTINE SUHDIR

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
!        F. Vana (29-Nov-2004): more flexibility in new HD set-up for M-F
!        R. El Khatib 05-02-15 Fix on LREPHD
!        F. Vana (15-Feb-2005): Split of the global LSLHD key.
!        F. Vana (September 2005): more freedom to SLHD sup. diff.
!     ------------------------------------------------------------------

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM

USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_SVD
USE YOMDYN   , ONLY : LNEWHD   ,LREPHD   ,&
 & RRDXTAU  ,RDAMPDIVS,&
 & RDAMPVORS,RDAMPVDS ,RDAMPHDS ,&
 & HDIRVOR  ,HDIRDIV  ,HDIRT    ,HDIRQ    ,HDIRO3   ,&
 & HDIRPD   ,HDIRVD   ,HDIRSP   ,HRDSRVOR ,HRDSRDIV ,&
 & HRDIRVOR ,HRDIRDIV ,HRDIRT   ,HRDIRQ   ,HRDIRO3  ,&
 & HRDIRPD  ,HRDIRVD  ,HRDIRSP  ,HRDSRVD  ,&
 & HDSRVOR  ,HDSRDIV  ,HDSRVD   ,&
 & RDAMPVOR ,RDAMPDIV ,RDAMPT   ,RDAMPQ   ,RDAMPO3  ,&
 & RDAMPPD  ,RDAMPVD  ,RDAMPSP
USE YOMGEM   , ONLY : RNLGINC
USE YOMDIM   , ONLY : NSMAX    ,NDLON

USE YOMCST   , ONLY : RA       ,RPI

USE YOMCT0B  , ONLY : LECMWF

USE PARKIND1  ,ONLY : JPRB     ,JPIB

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHDIRDIV, ZHDIRVOR, ZDELX, ZHDIR, ZHDSR, ZRHDSR,&
  &  ZRHDIR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDIR',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LECMWF .AND. (.NOT. LNEWHD)) THEN


!        1. FOR ECMWF (WHEN THE "OLD STYLE" IS KEPT):
!           COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------
!    (this computation is performed before namelist values are readed)

!        HD coefficients (unstretched geometry).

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

  ! This is just computation from defaults, so RDAMPOR should
  ! not be zero, but anyway...
  IF (RDAMPVOR /= 0._JPRB) THEN
    ZHDIRDIV = ZHDIRVOR / RDAMPVOR
  ELSE
    ZHDIRDIV = 0._JPRB
  ENDIF

  ZHDIRVOR = REAL(NINT(ZHDIRVOR,JPIB),JPRB)
  ZHDIRDIV = REAL(NINT(ZHDIRDIV,JPIB),JPRB)

!     transfer to module HD coefficients.

  HDIRDIV = ZHDIRDIV
  HDIRVOR = ZHDIRVOR
  HDIRT   = ZHDIRVOR
  HDIRQ   = ZHDIRVOR

  HDIRSP  = 0.0_JPRB
  HDIRO3  = 0.0_JPRB
  HDIRPD  = 0.0_JPRB
  HDIRVD  = 0.0_JPRB

ELSE

!     ------------------------------------------------------------------

!        2. FOR METEO-FRANCE AND LNEWHD OF ECMWF
!           COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

!        2.1: calculation of ZDELX: horizontal grid-point mesh size.

  IF (LELAM) THEN
    ZDELX=SQRT(0.5_JPRB*(EDELX*EDELX+EDELY*EDELY))
  ELSE
    ZDELX=2.0_JPRB*RPI*RA/REAL(NDLON,JPRB)
  ENDIF

!        2.2: horizontal diffusion coefficients.
!             (For ECMWF the HDIR[x] are used,
!              for M-F the reverse HRDIR[x] are used instead)

  IF (RRDXTAU /= 0.0_JPRB) THEN
    ZHDIR = ZDELX*((1.0_JPRB+0.5_JPRB*RNLGINC)**2.5_JPRB)/RRDXTAU
    IF(LREPHD) THEN
      ZHDIR =REAL(NINT(ZHDIR,JPIB),JPRB)
    ELSE
      ZRHDIR=RRDXTAU/(ZDELX*((1.0_JPRB+0.5_JPRB*RNLGINC)**2.5_JPRB))
    ENDIF

!    transfer to module HD coefficients

    ! divergence
    IF(RDAMPDIV > 0._JPRB) THEN
      HDIRDIV = ZHDIR * RDAMPDIV
      IF(LREPHD) THEN
        HDIRDIV =REAL(NINT(HDIRDIV,JPIB),JPRB)
        IF(HDIRDIV > 0._JPRB) THEN
          HRDIRDIV=1._JPRB/HDIRDIV
        ELSE
          HRDIRDIV=0._JPRB
        ENDIF
      ELSE
        HRDIRDIV=ZRHDIR/RDAMPDIV
      ENDIF
    ELSE
      HDIRDIV =0._JPRB
      HRDIRDIV=0._JPRB
    ENDIF

    ! vorticity
    IF(RDAMPVOR > 0._JPRB) THEN
      HDIRVOR = ZHDIR * RDAMPVOR
      IF(LREPHD) THEN
        HDIRVOR =REAL(NINT(HDIRVOR,JPIB),JPRB)
        IF(HDIRVOR > 0._JPRB) THEN
          HRDIRVOR=1._JPRB/HDIRVOR
        ELSE
          HRDIRVOR= 0._JPRB
        ENDIF
      ELSE
        HRDIRVOR=ZRHDIR/RDAMPVOR
      ENDIF
    ELSE
      HDIRVOR =0._JPRB
      HRDIRVOR=0._JPRB
    ENDIF

    ! temperature
    IF(RDAMPT > 0._JPRB) THEN
      HDIRT   = ZHDIR * RDAMPT
      IF(LREPHD) THEN
        HDIRT   =REAL(NINT(HDIRT,JPIB),JPRB)
        IF(HDIRT  > 0._JPRB) THEN
          HRDIRT  =1._JPRB/HDIRT
        ELSE
          HRDIRT  =0._JPRB
        ENDIF
      ELSE
        HRDIRT  =ZRHDIR/RDAMPT
      ENDIF
    ELSE
      HDIRT   =0._JPRB
      HRDIRT  =0._JPRB
    ENDIF

    !  humidity
    IF(RDAMPQ > 0._JPRB) THEN
      HDIRQ   = ZHDIR * RDAMPQ
      IF(LREPHD) THEN
        HDIRQ   =REAL(NINT(HDIRQ,JPIB),JPRB)
        IF(HDIRQ   > 0._JPRB) THEN
          HRDIRQ  =1._JPRB/HDIRQ
        ELSE
          HRDIRQ  =0._JPRB
        ENDIF
      ELSE
        HRDIRQ  =ZRHDIR/RDAMPQ
      ENDIF
    ELSE
     HDIRQ   =0._JPRB
     HRDIRQ  =0._JPRB
    ENDIF

    ! surface pressure
    IF(RDAMPSP > 0._JPRB) THEN
      HDIRSP  = ZHDIR * RDAMPSP
      IF(LREPHD) THEN
        HDIRSP  =REAL(NINT(HDIRSP,JPIB),JPRB)
        IF(HDIRSP  > 0._JPRB) THEN
          HRDIRSP =1._JPRB/HDIRSP
        ELSE
          HRDIRSP =0._JPRB
        ENDIF
      ELSE
        HRDIRSP =ZRHDIR/RDAMPSP
      ENDIF
    ELSE
      HDIRSP  =0._JPRB
      HRDIRSP =0._JPRB
    ENDIF

    ! ozone
    IF(RDAMPO3 > 0._JPRB) THEN
      HDIRO3  = ZHDIR * RDAMPO3
      IF(LREPHD) THEN
        HDIRO3  =REAL(NINT(HDIRO3,JPIB),JPRB)
        IF(HDIRO3  > 0._JPRB) THEN
          HRDIRO3 =1._JPRB/HDIRO3
        ELSE
          HRDIRO3 =0._JPRB
        ENDIF
      ELSE
        HRDIRO3 =ZRHDIR/RDAMPO3
      ENDIF
    ELSE
      HDIRO3  =0._JPRB
      HRDIRO3 =0._JPRB
    ENDIF

    ! pressure departure (NH)
    IF(RDAMPPD > 0._JPRB) THEN
      HDIRPD  = ZHDIR * RDAMPPD
      IF(LREPHD) THEN
        HDIRPD  =REAL(NINT(HDIRPD,JPIB),JPRB)
        IF(HDIRPD > 0._JPRB) THEN
          HRDIRPD =1._JPRB/HDIRPD
        ELSE
          HRDIRPD =0._JPRB
        ENDIF
      ELSE
        HRDIRPD =ZRHDIR/RDAMPPD
      ENDIF
    ELSE
      HDIRPD  =0._JPRB
      HRDIRPD =0._JPRB
    ENDIF

    ! vertical divergence (NH)
    IF(RDAMPVD > 0._JPRB) THEN
      HDIRVD  = ZHDIR * RDAMPVD
      IF(LREPHD) THEN
        HDIRVD  =REAL(NINT(HDIRVD,JPIB),JPRB)
        IF(HDIRVD  > 0._JPRB) THEN
          HRDIRVD =1._JPRB/HDIRVD
        ELSE
          HRDIRVD =0._JPRB
        ENDIF
      ELSE
        HRDIRVD =ZRHDIR/RDAMPVD
      ENDIF
    ELSE
      HDIRVD  =0._JPRB
      HRDIRVD =0._JPRB
    ENDIF

  ELSE
    HDIRVOR = 0.0_JPRB
    HRDIRVOR= 0.0_JPRB
    HDIRDIV = 0.0_JPRB
    HRDIRDIV= 0.0_JPRB
    HDIRT   = 0.0_JPRB
    HRDIRT  = 0.0_JPRB
    HDIRQ   = 0.0_JPRB
    HRDIRQ  = 0.0_JPRB
    HDIRO3  = 0.0_JPRB
    HRDIRO3 = 0.0_JPRB
    HDIRPD  = 0.0_JPRB
    HRDIRPD = 0.0_JPRB
    HDIRVD  = 0.0_JPRB
    HRDIRVD = 0.0_JPRB
    HDIRSP  = 0.0_JPRB
    HRDIRSP = 0.0_JPRB
  ENDIF

ENDIF
  

!     ------------------------------------------------------------------

!        3. COMPUTATION OF SLHD SUPPORTING DIFFUSION
!        ----------------------------------------------------
!        This diffusion is available just in the modern
!        spectral diffusion set-up form

IF (LSLHD_W .OR. LSLHD_SVD) THEN
  IF(LREPHD) THEN
    IF(RDAMPHDS /= 0._JPRB) THEN
      ZHDSR = ZHDIR / RDAMPHDS
      ZHDSR = REAL(NINT(ZHDSR),JPRB)
    ELSE
      ZHDSR = 0.0_JPRB
    ENDIF  
    IF(ZHDSR /= 0._JPRB) THEN
      ZRHDSR = 1.0_JPRB/ZHDSR
    ELSE
      ZRHDSR = 0.0_JPRB
    ENDIF
  ELSE
    ZRHDSR = RDAMPHDS * ZRHDIR
  ENDIF

  ! vorticity
  IF (LSLHD_W .AND. (RDAMPVORS /= 0._JPRB)) THEN
    HDSRVOR  = ZHDSR  * RDAMPVORS
    IF(LREPHD) THEN
      HDSRVOR  =REAL(NINT(HDSRVOR,JPIB),JPRB)
      IF(HDSRVOR /= 0._JPRB) THEN
        HRDSRVOR = 1._JPRB/HDSRVOR
      ELSE
        HRDSRVOR = 0._JPRB
      ENDIF
    ELSE
      HRDSRVOR = ZRHDSR / RDAMPVORS
    ENDIF
  ELSE
    HDSRVOR  = 0._JPRB
    HRDSRVOR = 0._JPRB
  ENDIF

  ! divergence
  IF (LSLHD_W .AND. (RDAMPDIVS /= 0._JPRB)) THEN
    HDSRDIV = ZHDSR  *  RDAMPDIVS
    IF(LREPHD) THEN
      HDSRDIV =REAL(NINT(HDSRDIV,JPIB),JPRB)
      IF(HDSRDIV /= 0._JPRB) THEN
        HRDSRDIV = 1._JPRB/HDSRDIV
      ELSE
        HRDSRDIV = 0._JPRB
      ENDIF
    ELSE
      HRDSRDIV = ZRHDSR / RDAMPDIVS
    ENDIF
  ELSE
    HDSRDIV  = 0._JPRB
    HRDSRDIV = 0._JPRB
  ENDIF

  ! vertical divergence (NH)
  IF (LSLHD_SVD .AND. (RDAMPVDS /= 0._JPRB)) THEN
    HDSRVD = ZHDSR * RDAMPVDS
    IF(LREPHD) THEN
      HDSRVD =REAL(NINT(HDSRVD,JPIB),JPRB)
      IF(HDSRVD /= 0._JPRB) THEN
        HRDSRVD  = 1._JPRB/HDSRVD
      ELSE
        HRDSRVD  = 0._JPRB
      ENDIF
    ELSE
      HRDSRVD = ZRHDSR / RDAMPVDS
    ENDIF
  ELSE
    HDSRVD  = 0._JPRB
    HRDSRVD = 0._JPRB
  ENDIF

ELSE
  HDSRVOR  = 0.0_JPRB
  HDSRDIV  = 0.0_JPRB
  HDSRVD   = 0.0_JPRB
  HRDSRVOR = 0.0_JPRB
  HRDSRDIV = 0.0_JPRB
  HRDSRVD  = 0.0_JPRB
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDIR',1,ZHOOK_HANDLE)
END SUBROUTINE SUHDIR
