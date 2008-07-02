 SUBROUTINE GRG_NOX2NO2 (KIDIA  , KFDIA  , KLON  , KLEV,  PRS1,  PRSF1, PTP, &
 &       PNOX , PO3, PSZA, PALB, PNO2 )

! PURPOSE
! -------
!  Diagnostic interconversion nox to no2 
!  
! INTERFACE.
! ----------
! GRG_NOX2NO2 CALLED FROM *CALLPAR.

! INPUTS:
! -------
! PNOX    (KLON,KLEV)   : CONCENTRATION OF NOX           (kg/kg)
! PO3     (KLON,KLEV)   : CONCENTRATION OF O3            (kg/kg)
! PSZA    (KLON)              : COS OF SZA                
! PALB    (KLON)              : surface albedo
! PRS1    (KLON,0:KLEV)       : HALF-LEVEL PRESSURE           (Pa)
! PRSF1    (KLON,KLEV)        : Full-LEVEL PRESSURE           (Pa)
! PTP     (KLON,KLEV)         : FULL-LEVEL TEMPERATURE (W. DYN.TEND.) (K)

! OUTPUTS
! -------
!! PNO2    (KLON,KLEV,KTRAC)   : CONCENTRATION OF NO2           (kg/kg)

!     AUTHOR.
!     -------
!        JOHANNES FLEMMING based on Antje Dethof & TM5 

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2006-12-15


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RD, RG, RPI, RNAVO
USE YOERDI   , ONLY : RRAE
USE YOMDIM   , ONLY : NPPM

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV

REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)   
REAL(KIND=JPRB),INTENT(IN)    :: PNOX(KLON,KLEV) 
REAL(KIND=JPRB),INTENT(IN)    :: PO3(KLON,KLEV) 
REAL(KIND=JPRB),INTENT(IN)    :: PSZA(KLON)          
REAL(KIND=JPRB),INTENT(IN)    :: PALB(KLON)          


REAL(KIND=JPRB),INTENT(OUT)   :: PNO2(KLON,KLEV) 

!*       0.2  Local Variables
!             ---------

REAL(KIND=JPRB)     :: ZSOL(KLON)
REAL(KIND=JPRB)     :: ZSZA(KLON)
REAL(KIND=JPRB)     :: ZJNO2(KLON,KLEV) ! NO2 photolysis
REAL(KIND=JPRB)     :: ZRGI,ZCRAE 
REAL(KIND=JPRB)     :: ZCOLO3(KLON,0:KLEV) 
REAL(KIND=JPRB)     :: ZRXP(KLON,0:KLEV,NPPM)
INTEGER(KIND=JPIM)  :: JL, JLEV

!REAL(KIND=JPRB) , PARAMETER :: ZC1=1.7E-12_JPRB,ZC2=-1310.0_JPRB
! new constants from std_CY32R1_coupled_bufr2odb/ifs/pp_obs/gpnox.F90
REAL(KIND=JPRB) ,  PARAMETER :: ZC1=3.0E-12_JPRB,ZC2=-1500.0_JPRB   !From Sander et al. (2003)
REAL(KIND=JPRB) , PARAMETER :: ZC3=4.5E19_JPRB

REAL(KIND=JPRB) :: ZC4, ZRHO
REAL(KIND=JPRB) :: ZRATIO
REAL(KIND=JPRB) :: ZZN,ZZK,ZO3mol,ZZB
REAL(KIND=JPRB) :: ZDELP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "grg_jno2.intfb.h"

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRG_NOX2NO2',0,ZHOOK_HANDLE)


!*       1.   COMPUTE photolysis frequency for NO2

!*       1.1  Convert  COS(SZA) to solar elevation 

DO JL=KIDIA,KFDIA
  ZSOL(JL) = 90.0_JPRB -  ACOS(PSZA(JL)) / RPI* 180_JPRB
ENDDO

!*       1.2  Compute full level O3 TC 

ZRGI=1.0_JPRB/RG

DO JL=KIDIA,KFDIA
  ZCOLO3(JL,0)=0.0_JPRB
ENDDO

DO JLEV=1,KLEV
  DO JL=KIDIA,KFDIA
    ZDELP=PRS1(JL,JLEV)-PRS1(JL,JLEV-1)
    ZCOLO3(JL,JLEV)=ZCOLO3(JL,JLEV-1)+MAX(0.0_JPRB,PO3(JL,JLEV))*ZDELP*ZRGI
  ENDDO
ENDDO

! 1.3 Calculate J(NO2)

! vom radintg.F90  correct for earth curvature
ZCRAE=RRAE*(RRAE+2.0_JPRB)

! SET UP SOLAR ZENITH ANGLE, CORRECTED FOR EARTH'S CURVATURE
DO JL=KIDIA,KFDIA
  IF (PSZA(JL) > 1.E-10_JPRB) THEN
    ZSZA(JL)=RRAE/(SQRT(PSZA(JL)**2+ZCRAE)-PSZA(JL))
  ELSE
    ZSZA(JL)= RRAE/SQRT(ZCRAE)
  ENDIF 
ENDDO

DO JLEV=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRXP(JL,JLEV,1)=PRS1(JL,JLEV)
    ZRXP(JL,JLEV,2)=PRSF1(JL,JLEV)
    ZRXP(JL,JLEV,3)=LOG(PRS1(JL,JLEV))
    ZRXP(JL,JLEV,4)=LOG(PRSF1(JL,JLEV))
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  ZRXP(JL,0,1)=PRS1(JL,0)
  ZRXP(JL,0,2)=0.1_JPRB
  ZRXP(JL,0,3)=LOG(0.1_JPRB)
  ZRXP(JL,0,4)=LOG(0.1_JPRB)
ENDDO

 CALL GRG_JNO2(KLON,KIDIA,KFDIA,KLEV,ZCOLO3(1,1),PTP(1,1),ZSOL,PALB,ZJNO2, ZRXP)

! 1.4 Calculate K(O3), and NOX/NO2 ratio 

  ZC4= RNAVO / (1000000.0_JPRB * 0.048_JPRB) 

DO JLEV=1,KLEV
  DO JL=KIDIA,KFDIA
! Determine ZRATIO=NO2/NOx
 IF (PSZA(JL) >= 0.01_JPRB) THEN 
    ZZK=ZC1*EXP(ZC2/PTP(JL,JLEV))
    ZZN=ZJNO2(JL,JLEV)/ZZK
    ZRHO = PRSF1(JL,JLEV)/(RD*(PTP(JL,JLEV)))
!    ZO3mol = PO3(JL,JLEV) * ZRHO * ZC4  
!    ZO3mol = (PO3(JL,JLEV) +0.5 * PSZA(JL) * PO3(JL,KLEV))* ZRHO * ZC4 
    ZO3mol = (PO3(JL,JLEV) +0.5 * PSZA(JL) * 1.3E-7 )* ZRHO * ZC4
!         QPROGRG(JL,JK,IGRG,IBL)=1000000.0_JPRB*ZMOLAR*ZLOCGP(JL,JK,IBL) & 
!            & / ( RNAVO * ZRHO)  
!    ZO3mol=ZC3*PO3(JL,JLEV) ! mmr in mol/cm3 ????
    ZZB=1.0_JPRB + ZZN/ZO3mol
    ZRATIO=1.0_JPRB/ZZB
  ELSE
    ZRATIO=1.0_JPRB
  ENDIF
  PNO2(JL,JLEV)=PNOX(JL,JLEV)*ZRATIO  
!  PNO2(JL,JLEV)=ZJNO2(JL,JLEV)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('GRG_NOX2NO2',1,ZHOOK_HANDLE )
END SUBROUTINE GRG_NOX2NO2
