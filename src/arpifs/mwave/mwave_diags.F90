SUBROUTINE MWAVE_DIAGS ( &
 & KLEV,            &  ! in: dimensions   
 & ksat,            &  ! in: satellite ID (for mwave) 
 & yd_mwave_phys,   &  ! in: 2d/3d fields, FW
 & pdiag            )  ! inout: diagnostics array

!**** 4D-Var in clouds/precipitation for microwave radiances 

!     Diagnostics and observation error calculations used by all 
!     mwave_obsop_* routines

!     Also provides TL and adjoint calculations via optional variables

!     Modifications:
!     23-Sep-2008    Alan Geer  Initial version
!     04-Aug-2009    Alan Geer  New error formulation (eventually may mean 
!                               errors part of this function will be pointless)
!     07-Apr-2010    Alan Geer  Changed routine name and removed old error stuff
!     21-Oct-2014    Alan Geer  UTH diagnostic (for 183 GHz studies)

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMMWAVE, ONLY: MWAVE_PHYS_TYPE
USE PARMWAVE, ONLY: IMWAVE_RAIN_SFC, IMWAVE_SNOW_SFC, &
  & IMWAVE_TCWV, IMWAVE_TCLW, IMWAVE_TCIW, IMWAVE_RWP, IMWAVE_SWP, IMWAVE_UTH, & 
  & NMWAVE_DIAG, IMWAVE_THETA700, IMWAVE_THETASFC
USE YOMCST  , ONLY: RG, RD, RCPD

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM), INTENT    (IN) :: KLEV, KSAT
TYPE (MWAVE_PHYS_TYPE), INTENT (IN) :: YD_MWAVE_PHYS 
REAL (KIND=JPRB), INTENT    (INOUT) :: PDIAG(NMWAVE_DIAG)

!* OTHER
INTEGER (KIND=JPIM) :: ILEV

INTEGER (KIND=JPIM) :: JP
INTEGER (KIND=JPIM), DIMENSION(1)     :: JJ
INTEGER (KIND=JPIM) :: IMIN(1), IUTH_TOP, IUTH_BOT

REAL    (KIND=JPRB), DIMENSION (KLEV) :: ZRH, ZPES
REAL    (KIND=JPRB), DIMENSION (KLEV) :: ZDP, ZDLNP, ZDZ, ZRHOAIR_RAIN, ZRHOAIR_SNOW
REAL    (KIND=JPRB) :: ZCONV_RAIN (2), ZCONV_SNOW (2)
REAL    (KIND=JPRB), PARAMETER :: ZEM3 = 0.001_JPRB

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE

#include "gprh.intfb.h"
#include "mwave_share_rtcoeff.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_DIAGS',0,ZHOOK_HANDLE)

CALL MWAVE_SHARE_RTCOEFF (ZCONV_RAIN, ZCONV_SNOW, KSAT) 

!* Calculate condensate paths 
ZDLNP (1) = 0.0_JPRB
DO ILEV = 1, KLEV
  ZDP (ILEV) = YD_MWAVE_PHYS % PH (ILEV+1) - YD_MWAVE_PHYS % PH (ILEV)
  IF (ILEV > 1) ZDLNP (ILEV) = LOG (YD_MWAVE_PHYS % PH (ILEV+1) / YD_MWAVE_PHYS % PH (ILEV))  
  ZDZ (ILEV) = YD_MWAVE_PHYS % T (ILEV) * ZDLNP (ILEV) * RD / RG 
ENDDO 

PDIAG (IMWAVE_RAIN_SFC) =      YD_MWAVE_PHYS % RFL (KLEV) + YD_MWAVE_PHYS % CRFL (KLEV) 
PDIAG (IMWAVE_SNOW_SFC) =      YD_MWAVE_PHYS % SFL (KLEV) + YD_MWAVE_PHYS % CSFL (KLEV)
PDIAG (IMWAVE_TCWV)     = SUM (YD_MWAVE_PHYS % Q   (1:KLEV) * ZDP / RG)
PDIAG (IMWAVE_TCLW)     = SUM (YD_MWAVE_PHYS % CWC (1:KLEV) * ZDP / RG)
PDIAG (IMWAVE_TCIW)     = SUM (YD_MWAVE_PHYS % CIC (1:KLEV) * ZDP / RG)
   
! Katrin Lonitz
! compute potential temperature in 700hPa and at surface
! if the surface pressure smaller equals 700hPa then set t700 to t at surface, t(klev)
JJ = MAXLOC(YD_MWAVE_PHYS % P,MASK=YD_MWAVE_PHYS % P .LE. 70000.0_JPRB)
JP = JJ(1)  

IF ( JP .EQ. KLEV ) THEN
  PDIAG (IMWAVE_THETA700) = YD_MWAVE_PHYS % T(KLEV) * (100000.0_JPRB/YD_MWAVE_PHYS % P(KLEV)) ** (2.0_JPRB/7.0_JPRB) ! (rd/rcpd) = 2/7
ELSE
  PDIAG (IMWAVE_THETA700) = (YD_MWAVE_PHYS % T (JP) + (70000.0_JPRB - YD_MWAVE_PHYS % P (JP)) &
                                                     & /(YD_MWAVE_PHYS % P (JP+1) - YD_MWAVE_PHYS % P (JP)) &
    & * (YD_MWAVE_PHYS % T (JP+1) - YD_MWAVE_PHYS % T (JP))) * (100000.0_JPRB/70000.0_JPRB) ** (2.0_JPRB/7.0_JPRB) ! (rd/rcpd) = 2/7
END IF

PDIAG (IMWAVE_THETASFC) = YD_MWAVE_PHYS % T(KLEV) * (100000.0_JPRB/YD_MWAVE_PHYS % P(KLEV)) ** (2.0_JPRB/7.0_JPRB) ! (rd/rcpd) = 2/7


ZRHOAIR_RAIN (:) = 0.0_JPRB
ZRHOAIR_SNOW (:) = 0.0_JPRB
     
WHERE (YD_MWAVE_PHYS % RFL + YD_MWAVE_PHYS % CRFL > 0.0_JPRB) &
  & ZRHOAIR_RAIN = ZEM3 * (((YD_MWAVE_PHYS % RFL + YD_MWAVE_PHYS % CRFL) &
  &                            * ZCONV_RAIN (1)) ** ZCONV_RAIN (2))
WHERE (YD_MWAVE_PHYS % SFL + YD_MWAVE_PHYS % CSFL > 0.0_JPRB) &
  & ZRHOAIR_SNOW = ZEM3 * (((YD_MWAVE_PHYS % SFL + YD_MWAVE_PHYS % CSFL) &
  &                            * ZCONV_SNOW (1)) ** ZCONV_SNOW (2))

PDIAG (IMWAVE_RWP) = SUM (ZDZ (1:KLEV) * ZRHOAIR_RAIN (1:KLEV))
PDIAG (IMWAVE_SWP) = SUM (ZDZ (1:KLEV) * ZRHOAIR_SNOW (1:KLEV))

! Upper tropopshere humidity (UTH) as DZ-weighted average water-relative RH from 200-500hPa
CALL GPRH(.TRUE., 1, 1, 1, KLEV, 1.2_JPRB, 0.0_JPRB, YD_MWAVE_PHYS % Q (1:KLEV), &
  & YD_MWAVE_PHYS % T (1:KLEV), YD_MWAVE_PHYS % P (1:KLEV), ZPES(1:KLEV), ZRH(1:KLEV))
IMIN = MINLOC(ABS(YD_MWAVE_PHYS % P (:) - 20000.0_JPRB))
IUTH_TOP = IMIN(1)
IMIN = MINLOC(ABS(YD_MWAVE_PHYS % P (:) - 50000.0_JPRB))
IUTH_BOT = IMIN(1)
IF (IUTH_TOP < IUTH_BOT) THEN  
  PDIAG (IMWAVE_UTH) = SUM (ZDZ (IUTH_TOP:IUTH_BOT) * ZRH (IUTH_TOP:IUTH_BOT)) / SUM (ZDZ (IUTH_TOP:IUTH_BOT)) 
ELSE
  PDIAG (IMWAVE_UTH) = 0.0_JPRB
ENDIF

IF (LHOOK) CALL DR_HOOK ('MWAVE_DIAGS',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_DIAGS
