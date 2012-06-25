SUBROUTINE SUCLDP

!**** *SUCLDP*   - INITIALIZE COMMON YOECLD CONTROLLING *CLOUDSC*

!     PURPOSE.
!     --------
!           INITIALIZE YOECLDP

!**   INTERFACE.
!     ----------
!        CALL *SUCLDP* FROM *SUPHEC*
!              ------        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECLDP

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "INTEGRATED FORECASTING SYSTEM"

!     AUTHOR.
!     -------
!        C.JAKOB   *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-02-07
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Ko"hler &   03-Dec-2004 total water variance setup for
!        A.Tompkins                moist advection-diffusion PBL and
!                                  7200s autoconversion timescale (RKCONV)
!                                  instead of 10000s
!        A.Tompkins/JJM 20080729   cloud-aerosol interactions
!        R.Forbes      28-May-2008 Changed factor in RTAUMEL from 1.5 to 0.66 
!        P.Bechtold    19-Jan-2009 Changed RCLDIFF from 3.E-6 to 5.E-6
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RG
USE YOECLDP  , ONLY :  RAMID    ,RCLDIFF  ,RCLCRIT  ,RKCONV   ,&
 & RPRC1    ,RPRC2    ,RCLDMAX  ,RPECONS  ,RTAUMEL  ,&
 & RENTRTU  ,RENTRRA  ,RAMIN    ,RLMIN    ,RASMICE  ,&
 & RBSMICE  ,RSATQ    ,RKOOPTAU ,NSSOPT   ,&
 & RLCRITSNOW         ,RSNOWLIN1,RSNOWLIN2,RVICE    ,&
 & RBETAP1  ,NSHAPEP  ,NSHAPEQ  ,NBETA    ,RBETA    ,& 
 & RNICE    ,RCCN, &
 & NAERCLD  ,&
 & LAERLIQAUTOLSP, LAERLIQAUTOCP, LAERLIQAUTOCPB, &
 & LAERLIQCOLL, LAERICESED, LAERICEAUTO, &
 & RCCNOM   ,RCCNSS   ,RCCNSU
USE YOMLUN   , ONLY : NULNAM    ,NULOUT  

IMPLICIT NONE

REAL(KIND=JPRB) :: ZX
INTEGER(KIND=JPIM) :: IX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "namcldp.h"

!*       1.    SET VALUES
!              ----------

IF (LHOOK) CALL DR_HOOK('SUCLDP',0,ZHOOK_HANDLE)
RAMID=0.8_JPRB
RCLDIFF=3.E-6_JPRB ! attention this is modified in cloudsc.F90 for KTYPE=2
RCLDIFF=5.E-6_JPRB


RCLCRIT=0.3E-3_JPRB
RKCONV=1._JPRB/7200._JPRB   ! 1/autoconversion time scale
RKCONV=1._JPRB/6000._JPRB   
RPRC1=100._JPRB
RPRC2=0.5_JPRB
RCLDMAX=5.E-3_JPRB

! Snow auto conversion constants
RLCRITSNOW=3.0E-5_JPRB
RSNOWLIN1=1.0e-3_JPRB ! Lin et al. 83
RSNOWLIN2=0.025_JPRB  ! Lin et al. 83

! ice sedimentation base fall speed
RVICE=0.15_JPRB

! default ice number and liq ccn 
RNICE=0.027_JPRB 
RCCN=125.0_JPRB

RPECONS=5.44E-4_JPRB/RG
RTAUMEL=5._JPRB*3.6E3_JPRB*0.66_JPRB

RENTRTU=0.5_JPRB
RENTRRA=0.5_JPRB

RAMIN=1.E-8_JPRB
RLMIN=1.E-8_JPRB

RASMICE=0.252_JPRB
RBSMICE=0.837_JPRB

RSATQ=1.0E-7_JPRB
RKOOPTAU=10800._JPRB

NSSOPT=1 ! Tompkins supersaturation scheme

! NAERCLD
! aerosol-cloud indirect effects
! 
NAERCLD=0 ! 0 = no aerosol interactions
LAERLIQAUTOLSP = .FALSE.
LAERLIQAUTOCP  = .FALSE.
LAERLIQAUTOCPB = .FALSE.
LAERLIQCOLL    = .FALSE.
LAERICESED     = .FALSE.
LAERICEAUTO    = .FALSE.

!-- relationship aerosol mass - CCN numbers (Menon et al., 2002, JAS 59, 695)
RCCNOM = 0.13_JPRB
RCCNSS = 0.05_JPRB
RCCNSU = 0.50_JPRB 

! variance definitions
NSHAPEP=1.0_JPRB+SQRT(2.0_JPRB)
NSHAPEQ=1.0_JPRB+SQRT(2.0_JPRB)
NBETA=100 ! must equal array size of RBETA
DO IX=0,NBETA
  ZX=REAL(IX)/NBETA
  ZX=MAX(MIN(ZX,1.0_JPRB),0.0_JPRB)
  RBETA(IX)  =BETAI(NSHAPEP,NSHAPEQ,ZX)
  RBETAP1(IX)=BETAI(NSHAPEP+1,NSHAPEQ,ZX)
ENDDO

!------------------------------------------------------------
! override the options for the cloud scheme from the namelist
!------------------------------------------------------------

CALL POSNAM(NULNAM,'NAMCLDP')
READ (NULNAM,NAMCLDP)

LAERLIQAUTOLSP = BTEST(NAERCLD,0)
LAERLIQAUTOCP  = BTEST(NAERCLD,1)
LAERLIQAUTOCPB = BTEST(NAERCLD,2)
LAERLIQCOLL    = BTEST(NAERCLD,3)
LAERICESED     = BTEST(NAERCLD,4)
LAERICEAUTO    = BTEST(NAERCLD,5)

! check: Can't not have both LAERLIQAUTOCP and LAERLIQAUTOCPB
IF (LAERLIQAUTOCPB .AND. LAERLIQAUTOCP) THEN
  WRITE(NULOUT,'("Resetting LAERLIQAUTOCP, choose one convective option only!")')
  LAERLIQAUTOCP=.FALSE.
ENDIF

WRITE(NULOUT,'("SUCLDP: NAERCLD=",I2)')NAERCLD
IF (LAERLIQAUTOLSP) WRITE(NULOUT,'("SUCLDP: LAERLIQAUTOLSP ON")')
IF (LAERLIQAUTOCP)  WRITE(NULOUT,'("SUCLDP: LAERLIQAUTOCP  ON")') 
IF (LAERLIQAUTOCPB) WRITE(NULOUT,'("SUCLDP: LAERLIQAUTOCPB  ON")') 
IF (LAERLIQCOLL)    WRITE(NULOUT,'("SUCLDP: LAERLIQCOLL    ON")') 
IF (LAERICESED)     WRITE(NULOUT,'("SUCLDP: LAERICESED     ON")') 
IF (LAERICEAUTO)    WRITE(NULOUT,'("SUCLDP: LAERICEAUTO    ON")') 
WRITE(NULOUT,'("SUCLDP: NCCNOM=",F8.3,2X,"NCCNSS=",F8.3,2X,"NCCNSU=",F8.3)') RCCNOM,RCCNSS,RCCNSU

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCLDP',1,ZHOOK_HANDLE)

!-----------------------------------------------------------------------
CONTAINS
FUNCTION BETAI(PP,PQ,PX)

  ! Description:
  !
  ! USES betacf,gammln Returns the incomplete beta function I x (a; b).  
  !
  ! Method:
  !   See Numerical Recipes (Fortran)
  !
  ! Author:
  !   A. Tompkins 2000
  !
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE

  ! input parameters:
REAL(KIND=JPRB)   ,INTENT(IN)    :: PP ! beta shape parameters
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ ! beta shape parameters
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX ! integration limit  

  !  local scalars: 
REAL(KIND=JPRB) :: Z_BT, BETAI 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUCLDP:BETAI',0,ZHOOK_HANDLE)
IF(PX>0.0_JPRB .AND. PX<1.0_JPRB )THEN !FACTORS IN FRONT OF THE CONTINUED FRACTION. 
  Z_BT=EXP(GAMMLN(PP+PQ)-GAMMLN(PP)-GAMMLN(PQ)+PP*LOG(PX)+PQ*LOG(1.0_JPRB-PX)) 
ELSE  
  Z_BT=0.0_JPRB 
ENDIF 
IF(PX<(PP+1.0_JPRB)/(PP+PQ+2.0_JPRB))THEN ! USE CONTINUED FRACTION DIRECTLY.
  BETAI=Z_BT*BETACF(PP,PQ,PX)/PP 
  IF (LHOOK) CALL DR_HOOK('SUCLDP:BETAI',1,ZHOOK_HANDLE)
  RETURN 
ELSE 
  BETAI=1.0_JPRB-Z_BT*BETACF(PQ,PP,1.0_JPRB-PX)/PQ !
!   use continued fraction after making the symmetry transformation. 
  IF (LHOOK) CALL DR_HOOK('SUCLDP:BETAI',1,ZHOOK_HANDLE)
  RETURN 
ENDIF 
IF (LHOOK) CALL DR_HOOK('SUCLDP:BETAI',1,ZHOOK_HANDLE)
END FUNCTION BETAI

!-----------------------------------------------------------------------

FUNCTION BETACF(PP,PQ,PX) 
  ! Description:
  !
  !  used by betai: evaluates continued fraction for incomplete 
  !  beta function by modified lentz's method ( x 5.2). 
  !  first step of lentz's method. 
  !
  ! Method:
  !   See Numerical Recipes (Fortran)
  !
  ! Author:
  !   A. Tompkins 2000
  !
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE

  ! input parameters:
REAL(KIND=JPRB)   ,INTENT(IN)    :: PP  ! beta shape parameters
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ  ! beta shape parameters
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX  ! integration limit  

INTEGER(KIND=JPIM) :: I_MAXIT, I_M,I_M2 
REAL(KIND=JPRB) :: ZEPS,Z_FPMIN,Z_AA,Z_C,Z_D,Z_DEL,Z_H,Z_QAB,Z_QAM,Z_QAP, BETACF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUCLDP:BETACF',0,ZHOOK_HANDLE)
I_MAXIT=100
ZEPS = 3.E-7_JPRB
Z_FPMIN=1.E-30_JPRB

Z_QAB=PP+PQ 

!  these q's will be used in factors that occur in the coe cients (6.4.6). 

Z_QAP=PP+1.0_JPRB
Z_QAM=PP-1.0_JPRB 
Z_C=1.0_JPRB 
Z_D=1.0_JPRB-Z_QAB*PX/Z_QAP 
IF(ABS(Z_D)<Z_FPMIN)Z_D=Z_FPMIN 
Z_D=1.0_JPRB/Z_D 
Z_H=Z_D 
I_M=1.0_JPRB
Z_DEL = 2.0_JPRB 
DO WHILE (ABS(Z_DEL-1.0_JPRB)>ZEPS)
  I_M2=2*I_M 
  Z_AA=I_M*(PQ-I_M)*PX/((Z_QAM+I_M2)*(PP+I_M2))
  Z_D=1.0_JPRB+Z_AA*Z_D  ! one step (the even one) of the recurrence. 
  IF (ABS(Z_D)<Z_FPMIN)Z_D=Z_FPMIN 
  Z_C=1.0_JPRB+Z_AA/Z_C 
  IF (ABS(Z_C)<Z_FPMIN)Z_C=Z_FPMIN 
  Z_D=1.0_JPRB/Z_D 
  Z_H=Z_H*Z_D*Z_C 
  Z_AA=-(PP+I_M)*(Z_QAB+I_M)*PX/((PP+I_M2)*(Z_QAP+I_M2)) 
  Z_D=1.0_JPRB+Z_AA*Z_D ! next step of the recurrence (the odd one). 
  IF (ABS(Z_D)<Z_FPMIN)Z_D=Z_FPMIN 
  Z_C=1.0_JPRB+Z_AA/Z_C 
  IF(ABS(Z_C)<Z_FPMIN)Z_C=Z_FPMIN 
  Z_D=1.0_JPRB/Z_D 
  Z_DEL=Z_D*Z_C 
  Z_H=Z_H*Z_DEL 
  I_M=I_M+1.0_JPRB !*AMT*
  IF(I_M>I_MAXIT) THEN 
    Z_DEL=1.0_JPRB
  ENDIF  
ENDDO 
BETACF=Z_H 
IF (LHOOK) CALL DR_HOOK('SUCLDP:BETACF',1,ZHOOK_HANDLE)
END FUNCTION BETACF

!-----------------------------------------------------------------------

FUNCTION GAMMLN(P_XX) 

  ! Description:
  !
  ! Gamma function calculation
  ! returns the value ln[g(xx)] for xx > _ZERO_
  !
  ! Method:
  !   See Numerical Recipes
  !
  ! Author:
  !   A. Tompkins 2000
  !
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: P_XX

REAL(KIND=JPRB) :: GAMMLN
INTEGER(KIND=JPIM) :: J 
REAL(KIND=JPRB) :: Z_SER,Z_STP,Z_TMP,Z_X,Z_Y,Z_COF(6) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUCLDP:GAMMLN',0,ZHOOK_HANDLE)
Z_COF(:)= (/&
 & 76.18009172947146_JPRB, &
 & -86.50532032941677_JPRB, &
 & 24.01409824083091_JPRB, &
 & -1.231739572450155_JPRB, &
 & 0.1208650973866179E-2_JPRB, &
 & -.5395239384953E-5_JPRB/)  

Z_STP=2.5066282746310005_JPRB

Z_X=P_XX 
Z_Y=Z_X 
Z_TMP=Z_X+5.5_JPRB
Z_TMP=(Z_X+0.5_JPRB)*LOG(Z_TMP)-Z_TMP 
Z_SER=1.000000000190015_JPRB
DO J=1,6
  Z_Y=Z_Y+1.0_JPRB 
  Z_SER=Z_SER+Z_COF(J)/Z_Y 
ENDDO 
GAMMLN=Z_TMP+LOG(Z_STP*Z_SER/Z_X) 
IF (LHOOK) CALL DR_HOOK('SUCLDP:GAMMLN',1,ZHOOK_HANDLE)
END FUNCTION GAMMLN
END SUBROUTINE SUCLDP
