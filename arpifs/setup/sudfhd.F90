SUBROUTINE SUDFHD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST , ONLY :      RA
USE YOMDYN , ONLY : HDFRVOR ,HDFRDIV  ,HDFRT   ,HDFRQ   &
 & ,HDFRO3  ,HDFRSV   ,HDFRSP           &
 & ,RRDXTAU &
 & ,RDAMPDIV  
USE YOMDFHD , ONLY : REXPKDX ,REXPQG   ,ROOFRP
USE YOMGEM , ONLY : RNLGINC , RC2P1, RC2M1 
USE YOMLUN , ONLY : NULOUT  ,NULNAM
USE YOMLEG   , ONLY : RMU

#ifdef DOC

!**** *SUDFHD*  - Default value of Fourier Horizontal Diffusion Coefficients.

!     Purpose.
!     --------
!     Computes default values of Fourier Horizontal Diffusion Coefficients.
!           HDFRDIV: - E-folding time for divergence HD.
!           HDFRVOR:  - E-folding time for vorticity HD.
!           HDFRT:   - E-folding time for temperature HD.
!           HDFRQ:   - E-folding time for moisture HD.
!           HDFRO3:  - E-folding time for thermodynamical ozone HD.
!           HDFRSP:  - E-folding time for passive scalars HD.
!           HDFRSV:  - E-folding time for surface pressure HD.

!**   Interface.
!     ----------
!        *CALL* *SUDFHD

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------
!         COMMON YOMCST
!         COMMON YOMDIM
!         COMMON YOMDYN
!         COMMON YOMDFHD
!         COMMON YOMGEM
!         COMMON YOMLUN

!     Externals.
!     ----------
!        none.
!        Called by SUDYN.

!     Author.
!     -------
!        J. PADILLA BARBOSA (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original: March 2001.
!        M. Tolstykh (02/02): Bug corrections, checks on namelist values added
!        R. El Khatib 02-04 : roof ref. pressure.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB) ::   ZDFIMN, ZSFI1, ZSFI2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"

#include "namdfhd.h"

! Set-up default values

IF (LHOOK) CALL DR_HOOK('SUDFHD',0,ZHOOK_HANDLE)
REXPKDX = 1.0_JPRB
REXPQG = 0.5_JPRB
ROOFRP=1._JPRB

! Modify the default values if exist in namelist
!        ----------------------------------------------------

CALL POSNAM(NULNAM,'NAMDFHD')
READ (NULNAM,NAMDFHD)

! some checks

IF (REXPKDX < 0.0_JPRB .OR. REXPKDX > 4._JPRB) THEN
  WRITE(UNIT=NULOUT,FMT='('' ! REXPKDX < 0. OR > 4., FORCED TO 1. !!!'')')
  REXPKDX = 1.0_JPRB
ENDIF
IF (RDAMPDIV < 0.5_JPRB .OR. RDAMPDIV > 11._JPRB) THEN
  WRITE(NULOUT,FMT='('' ! RDAMPDIV < .5 OR > 11., FORCED TO 5. !!!'')')
  RDAMPDIV = 5._JPRB
ENDIF
IF (RRDXTAU < 0.5_JPRB .OR. RRDXTAU > 1000._JPRB) THEN
  WRITE(UNIT=NULOUT,FMT=  &
   & '('' ! RRDXTAU < 0.5 OR > 1000., FORCED TO 61.45 !!!'')')  
  RRDXTAU = 61.45_JPRB
ENDIF
IF (REXPQG < 0.0_JPRB .OR. REXPQG > 10._JPRB) THEN
  WRITE(UNIT=NULOUT,FMT=  &
   & '('' ! REXPQG < 0. OR > 10., FORCED TO 0.5 !!!'')')  
  REXPQG = 0.5_JPRB
ENDIF

!        2. COMPUTATION OF FOURIER HORIZONTAL DIFFUSION COEFFICIENTS.

!  minimum delta fi   
ZSFI2 = (RC2P1*RMU(2)+RC2M1)/(RC2P1+RC2M1*RMU(2))
ZSFI1 = (RC2P1*RMU(1)+RC2M1)/(RC2P1+RC2M1*RMU(1))
ZDFIMN = -ASIN(ZSFI2)+ASIN(ZSFI1)

HDFRDIV = RA * ZDFIMN / RRDXTAU &
 & *((0.5_JPRB*RNLGINC + 1.0_JPRB)**(1.0_JPRB + 3._JPRB*REXPQG))  

HDFRVOR = HDFRDIV * RDAMPDIV
HDFRT = HDFRVOR
HDFRQ = HDFRVOR
HDFRO3 = HDFRVOR
HDFRSP = 0.5 ! No diffusion for surface pressure!
HDFRSV = HDFRVOR

WRITE(NULOUT,FMT='('' RRDXTAU, DeltaFiMin='',2E15.8)') RRDXTAU,ZDFIMN
WRITE(UNIT=NULOUT,FMT='(''  RDAMPDIV  ='', E14.8)') RDAMPDIV
WRITE(UNIT=NULOUT,FMT='(''  REXPKDX  ='', E14.8)')  REXPKDX
WRITE(UNIT=NULOUT,FMT='(''  REXPQG  ='', E14.8)')   REXPQG
WRITE(UNIT=NULOUT,FMT='(''  ROOFRP  ='', E14.8)')   ROOFRP
WRITE(NULOUT,FMT='('' Default values for Fourier horizontal diffusion'')') 
WRITE(NULOUT,FMT='(''  (valid at the pole of interest) '')') 
WRITE(NULOUT,FMT= &
 & '(''  HDFRVOR ='', E15.8,''  HDFRDIV ='', E15.8)') HDFRVOR, HDFRDIV  
WRITE(NULOUT,FMT= &
 & '(''  HDFRT   ='', E15.8,''  HDFRQ   ='', E15.8)')  HDFRT, HDFRQ  
WRITE(NULOUT,FMT= &
 & '(''  HDFRO3  ='', E15.8,''  HDFRSV  ='', E15.8)') HDFRO3, HDFRSV  
!   WRITE(UNIT=NULOUT,FMT='(''  HDFRSP  ='', E15.8)')   HDFRSP

IF (LHOOK) CALL DR_HOOK('SUDFHD',1,ZHOOK_HANDLE)
END SUBROUTINE SUDFHD
