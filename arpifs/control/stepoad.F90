SUBROUTINE STEPOAD(CDCONF)

!**** *STEPOAD*  - Controls adjoint integration at lowest level

!     Purpose.
!     --------
!     Controls the adjoint integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOAD(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF             (in)
!   1 : configuration of IOPACK       write or read the trajectory
!   2 : configuration of TRANSINVHAD  inverse Legendre transform
!   2 : configuration of ETRANSINVHAD inverse North/South Fourier tr. (LAM)
!   3 : configuration of TRANSINVHAD  inverse Fourier transform
!   3 : configuration of ETRANSINVHAD inverse East/West Fourier tr. (LAM)
!   4 : configuration of GPCAD        grid point computations
!  (5 : configuration of POS          post processing           )
!  (6 : configuration of OBS          grid point calculations for analysis)
!   7 : configuration of TRANSDIRHAD  direct Fourier transform
!   7 : configuration of ETRANSDIRHAD direct East/West Fourier tr. (LAM)
!   8 : configuration of TRANSDIRHAD  direct Legendre transform
!   8 : configuration of ETRANSDIRHAD direct North/South Fourier tr. (LAM)
!   9 : configuration of (E)SPC..AD   spectral space computations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   C.Fischer: 01-03-14 merge Aladin with Arp/IFS version
!   G. Radnoti: 01-03-15 Aladin spectral transform package
!   J.Vivoda : 03-2002  PC schemes for NH dynamics (LPC_XXXX keys)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   K. Yessad (Sep 2010): organigramme simplification.
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : NCONF     ,NSTART   ,NSTOP    ,LOPDIS   ,LELAM
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMDYN   , ONLY : TDT
USE YOMLCZ   , ONLY : LFORCE   ,YSPFORCE
USE ELBC0A_MOD,ONLY : NECRIPL  ,NECOAD
USE ELBC0B_MOD,ONLY : LECOBI
USE CONTROL_VECTORS

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

TYPE(CONTROL_VECTOR) :: YL_ZVAGR
INTEGER(KIND=JPIM) :: IJUM

LOGICAL :: LLCPL, LL2D

REAL(KIND=JPRB) :: ZCT, ZJUM, ZVT, ZWT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "user_clock.h"
END INTERFACE

#include "abor1.intfb.h"
#include "cainin.intfb.h"
#include "ecoupl1ad.intfb.h"
#include "espcmad.intfb.h"
#include "etransdirhad.intfb.h"
#include "etransinvhad.intfb.h"
#include "iopack.intfb.h"
#include "opdis.intfb.h"
#include "scan2had.intfb.h"
#include "spcmad.intfb.h"
#include "spc2mad.intfb.h"
#include "transdirhad.intfb.h"
#include "transinvhad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPOAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    VARIOUS INITIALIZATIONS
!              -----------------------

CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
IJUM=NINT(MAX(ZJUM/100._JPRB,1.0_JPRB))
IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0)THEN
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOAD '',A9)') NSTEP,CDCONF
ENDIF
IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOAD ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
ENDIF

LL2D= NCONF/100 == 2 .OR. NCONF/10 == 42 .OR. NCONF/10 == 52

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  LLCPL = (LECOBI.AND.NECRIPL == 1) .AND.&
   & ((CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.&
   & CDCONF(6:6) == '1').AND.CDCONF(5:5) == '0') .AND.(NECOAD < 0)  
ELSE
  LLCPL=.FALSE.
ENDIF

!     ------------------------------------------------------------------

!*       1.    READ TRAJECTORY (NOT NORMALLY DONE HERE ANY LONGER).
!              ----------------------------------------------------

IF(CDCONF(1:1) /= '0')THEN
  CALL IOPACK(CDCONF(1:1))
ENDIF
!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN
  IF (LELAM) THEN
    IF (LL2D) THEN
      CALL ABOR1('STEPOAD : ESPC2MAD DOES NOT EXIST')
    ELSE
      CALL ESPCMAD(CDCONF(9:9))
    ENDIF
  ELSE
    IF (LL2D) THEN
      CALL SPC2MAD(CDCONF(9:9))
    ELSE
      CALL SPCMAD(CDCONF(9:9))
    ENDIF
    IF(LFORCE) THEN 
      IF(NSTEP==NSTOP2-1) YSPFORCE=0.0_JPRB
      CALL ALLOCATE_CTLVEC(YL_ZVAGR)
      CALL CAININ(YL_ZVAGR)
      YSPFORCE%DATA = TDT * YL_ZVAGR%DATA + YSPFORCE%DATA
      CALL DEALLOCATE_CTLVEC(YL_ZVAGR)
    ENDIF 
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(8:8) /= '0')THEN
  IF (LELAM) THEN
    CALL ETRANSDIRHAD(CDCONF)
    IF (LLCPL) CALL ECOUPL1AD
  ELSE
    CALL TRANSDIRHAD(CDCONF)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------
! Moved to CNT4AD
!     ------------------------------------------------------------------

!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF(CDCONF(3:7) /= '00000') THEN
  CALL SCAN2HAD(CDCONF)
ENDIF

!     ------------------------------------------------------------------
!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0')THEN
  IF (LELAM) THEN
    CALL ETRANSINVHAD(CDCONF)
  ELSE
    CALL TRANSINVHAD(CDCONF)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPOAD',1,ZHOOK_HANDLE)
END SUBROUTINE STEPOAD
