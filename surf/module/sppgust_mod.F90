MODULE SPPGUST_MOD
CONTAINS
SUBROUTINE SPPGUST(KIDIA, KFDIA, KLON &
 & , PUMLEV, PVMLEV, PGEOMLEV &
 & , PZ0MM, PZDL &
 & , PBUOM, PUCURR, PVCURR &
 ! OUTPUTS
 & , PMEAN, PGUST, PZIDLWV)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOS_CST   , ONLY : RG       ,&
 & RLVTT    ,RLSTT    ,RTT
USE YOS_EXCS  , ONLY : RCHBA    ,RCHBB    ,RCHBD    ,RCHB23A  ,&
 & RCHBBCD  ,RCHBCD   ,RCHETA   ,RCHETB   ,RCHBHDL  ,&
 & RCDHALF  ,RCDHPI2
USE YOS_EXC   , ONLY : RKAP     ,REPDU2

!     ------------------------------------------------------------------

!**   *SPPGUST* - COMPUTES THE area averaged 10 m wind and the gust

!     Author.
!     -------
!     A. Beljaars       E.C.M.W.F.    24/02/2000
!     A. Beljaars       E.C.M.W.F.    15/11/2001 Fix orography problem

!     Modifications.
!     --------------
!     S. Abdalla (ECMWF) 27.11.01: passing Zi/L (PZIDLWV) to wave model   
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     P. Viterbo  ECMWF  12/05/2005 Externalize SURF (based on vdfppgust)
!     A. Beljaars / T. Stockdale  05/01/2006   Ocean surface currents

!     PURPOSE
!     -------

!     Compute wind gusts

!     INTERFACE
!     ---------

!     *SPPGUST* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETERS (REAL):

!     *PUMLEV*       U-COMPONENT WIND AT T-1
!     *PVMLEV*       V-COMPONENT WIND AT T-1
!     *PGEOMLEV*     GEOPOTENTIAL AT T-1
!     *PZ0MM*        AERODYNAMIC ROUGHNESS LENGTH
!     *PZDL*         ZNLEV+Z0M DEVIDED BY OBUKHOV LENGTH
!     *PBUOM*        BUOYANCY FLUX

!     OUTPUT PARAMETERS (REAL):

!     *PMEAN*        AREA AVERAGED WIND SPEED AT 10 M INTERP. FROM KLEV
!     *PGUST*        WIND GUST AT 10 M
!     *PZIDLWV*      Zi/L used for gustiness in wave model
!                    NOTE: Only negative values of Zi/L are passed through
!                          PZIDLWV   (Positive values are set to ZERO!) 

!     METHOD
!     ------

!     MO scaling is used to estimate turbulence intensity               

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUMLEV(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVMLEV(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOMLEV(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ0MM(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZDL(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUOM(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUCURR(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCURR(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMEAN(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGUST(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZIDLWV(:) 

!*    LOCAL STORAGE
!     ----- -------

REAL(KIND=JPRB) ::    ZFKLEV(KLON)

INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) ::  Z10M, Z10MP, &
 & ZDL, &
 & ZL, ZNLEV, ZCON2, ZCON11, ZUGN1,&
 & ZPRM0, ZPR1, ZPRM1, ZPRM10,&
 & ZUGN, ZCZI, ZUSTAR,ZWST2,&
 & Z1D3, ZIPBL, ZIDL, ZU10, ZV10, ZOROC, ZLN10, ZLNNLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcsvdfs.h"

!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------

!     THIS SPECIFIES THE HEIGHT FOR U,V (10 M) 

IF (LHOOK) CALL DR_HOOK('SPPGUST_MOD:SPP_GUST',0,ZHOOK_HANDLE)
Z10M=10._JPRB
ZOROC=5._JPRB

!     For the gust model, a dimensionless number is 
!     used ZUG=(UMAX-U)/u*. It is computed from the gust model 
!     with Kaimal spectrum in (see Beljaars 1987, J. Atmos. Oc. Techn., 4, 
!     613-626). The number is reasonably constant for most conditions, 
!     but dependes on Zi/L in the same way as the standard deviation 
!     of horizontal wind (Panosky et al.1977). ZUG depends also on 
!     the assumed probabilty of exceedence P in the following way for 
!     zi/L large: 

!     P    !  0.10  0.25  0.50  0.75  0.90 
!     ------------------------------------   For an anemometer with 5 s averaging
!     ZUGN !  6.79  6.13  5.49  4.93  4.47

!     P    !  0.10  0.25  0.50  0.75  0.90 
!     ------------------------------------  For an anemometer with 3 s averaging
!     ZUGN !        6.70  6.05  5.49  

!     The stability function is ZUG=ZUGN*( 1+ (0.5/12.)zi/L )^(1./3.)

!     Recimputation with a integration time of 6000 s instead of 600 s
!     The choice of 10 min is for gusts with respect to 10 min averages. 
!     The choice of 100 min is for an area of 60 km at 10 m/s (more model compatible). 

!     P    !  0.10  0.25  0.50  0.75  0.90 
!     ------------------------------------  For an anemometer with 3 s averaging
!     ZUGN !        8.23  7.71  7.26 
!             These numbers apply at 20 m/s

ZUGN=7.71_JPRB
ZCZI=0.5_JPRB/12._JPRB
Z1D3=1._JPRB/3._JPRB
ZIPBL=1000._JPRB
ZCON2=2.0_JPRB/3._JPRB
ZCON11=EXP(ZUGN*RKAP)

DO JL=KIDIA,KFDIA
  IF (PBUOM(JL)  <=  0.0_JPRB) THEN
    ZWST2=0.0_JPRB
  ELSE
    ZWST2=(PBUOM(JL)*ZIPBL)**ZCON2
  ENDIF
  ZFKLEV(JL)=SQRT(MAX(REPDU2,(PUMLEV(JL)-PUCURR(JL))**2&
   & +(PVMLEV(JL)-PVCURR(JL))**2+ZWST2))
  PZIDLWV(JL)=0.0_JPRB
ENDDO

!     ------------------------------------------------------------------

!        2.   COMPUTE HORIZONTAL WIND AND GUTST
!             ---------------------------------

DO JL=KIDIA,KFDIA
  ZNLEV=PGEOMLEV(JL)/RG+PZ0MM(JL)
  ZDL=PZDL(JL)
  ZL=ZNLEV/PZDL(JL)

  IF (PZDL(JL)  >  RCHBHDL) THEN
    ZNLEV=RCHBHDL*ZL+PZ0MM(JL)
    ZDL=ZNLEV/ZL
  ENDIF

  Z10MP =Z10M+PZ0MM(JL)
  IF (Z10MP/ZL  >  RCHBHDL) THEN
    Z10MP=RCHBHDL*ZL+PZ0MM(JL)
  ENDIF

  IF (PZDL(JL)  >  0.0_JPRB) THEN
    ZPRM10=PSIMS(ZDL*Z10MP/ZNLEV)
    ZPRM1 =PSIMS(ZDL)
    ZPRM0 =PSIMS(ZDL*PZ0MM(JL)/ZNLEV)
  ELSE
    ZPRM10=PSIMU(ZDL*Z10MP/ZNLEV)
    ZPRM1 =PSIMU(ZDL)
    ZPRM0 =PSIMU(ZDL*PZ0MM(JL)/ZNLEV)
  ENDIF

!     AREA AVERAGE OF ABSOLUTE 10 M (TO BE USED FOR GUSTS)

  ZLNNLEV=(LOG(ZNLEV/PZ0MM(JL))-ZPRM1+ZPRM0)/RKAP
  ZLN10=(LOG(Z10MP/PZ0MM(JL))-ZPRM10+ZPRM0)/RKAP
  ZUSTAR=ZFKLEV(JL)/ZLNNLEV
  ZU10=(PUMLEV(JL)-PUCURR(JL))*ZLN10/ZLNNLEV+PUCURR(JL)
  ZV10=(PVMLEV(JL)-PVCURR(JL))*ZLN10/ZLNNLEV+PVCURR(JL)

  ZIDL=-ZIPBL*RKAP*PBUOM(JL)/ZUSTAR**3
  PMEAN(JL)=SQRT(ZU10**2+ZV10**2)

! ZUGN1=ZUGN for small PZOMM; The logarithmic term is to correct for irrealistic 
!          results over orography; based on idea that gust should 
!          correpond to logarithmic wind at some height. Results are 
!          not expected to have much value over orography. 

  ZUGN1=LOG((ZOROC*ZCON11+PZ0MM(JL))/(ZOROC+PZ0MM(JL)))/RKAP
  IF (ZIDL >= 0.) THEN
    PGUST(JL)=PMEAN(JL)+ZUSTAR*ZUGN1
  ELSE
    PGUST(JL)=PMEAN(JL)+ZUSTAR*ZUGN1*(1.0_JPRB-ZCZI*ZIDL)**Z1D3
    PZIDLWV(JL)=ZIDL  ! NOTE: Only negative values of Zi/L are
                      !       passed to wave model through PZIDLWV 
  ENDIF
  
ENDDO

IF (LHOOK) CALL DR_HOOK('SPPGUST_MOD:SPPGUST',1,ZHOOK_HANDLE)
END SUBROUTINE SPPGUST
END MODULE SPPGUST_MOD
