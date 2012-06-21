SUBROUTINE VDFPPGUST(KIDIA,KFDIA,KLON,KLEV,&
                    &PUM1  ,PVM1  ,PGEOM1,&
                    &PZ0MM ,PZDL  ,&
                    &PBUOM,&
! OUTPUTS
                    &PMEAN,PGUST,PZIDLWV)
!     ------------------------------------------------------------------

!**   *VDFPPCFL* - COMPUTES THE area averaged 10 m wind and the gust


!     Author.
!     -------
!     A. Beljaars       E.C.M.W.F.    24/02/2000
!     A. Beljaars       E.C.M.W.F.    15/11/2001 Fix orography problem

!     Modifications.
!     --------------
!     S. Abdalla (ECMWF) 27.11.01: passing Zi/L (PZIDLWV) to wave model   

!     PURPOSE
!     -------

!     Compute wind gusts

!     INTERFACE
!     ---------

!     *VDFPPGUST* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET


!     INPUT PARAMETERS (REAL):

!     *PUM1*         U-COMPONENT WIND AT T-1
!     *PVM1*         V-COMPONENT WIND AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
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

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV     ,&
            &RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,&
            &R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE   ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOEVDFS  , ONLY : RCHBA    ,RCHBB    ,RCHBD    ,RCHB23A  ,&
            &RCHBBCD  ,RCHBCD   ,RCHETA   ,RCHETB   ,RCHBHDL  ,&
            &RCDHALF  ,RCDHPI2
USE YOMLUN   , ONLY : NULERR
USE YOEVDF   , ONLY : RKAP     ,REPDU2

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON

REAL_B ::  PUM1(KLON,KLEV)    ,&
          &PVM1(KLON,KLEV)    ,&
          &PGEOM1(KLON,KLEV)  ,&
          &PZ0MM(KLON)        ,&
          &PZDL(KLON)         ,&
          &PBUOM(KLON)        ,&
          &PMEAN(KLON)        ,&
          &PGUST(KLON)

REAL_B ::  PZIDLWV(KLON)

!*    LOCAL STORAGE
!     ----- -------

INTEGER_M :: IWIND(KLON)
REAL_B ::    ZFKLEV(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: Z10DNL, Z10M, Z10MP, &
          &ZDL, &
          &ZL, ZNLEV, ZCON2, ZCON11, ZUGN1,&
          &ZPRM0, ZPRM1, ZPRM10, ZPRM2,&
          &ZUGN, ZCZI, ZUSTAR,ZWST2,&
          &Z1D3, ZIPBL, ZIDL, ZFF10, ZOROC


#include "fcvdfs.h"
#include "fcttre.h"

!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------

!     THIS SPECIFIES THE HEIGHT FOR U,V (10 M) 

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
!
!     P    !  0.10  0.25  0.50  0.75  0.90 
!     ------------------------------------   For an anemometer with 5 s averaging
!     ZUGN !  6.79  6.13  5.49  4.93  4.47
!
!
!     P    !  0.10  0.25  0.50  0.75  0.90 
!     ------------------------------------  For an anemometer with 3 s averaging
!     ZUGN !        6.70  6.05  5.49  
!
!     The stability function is ZUG=ZUGN*( 1+ (0.5/12.)zi/L )^(1./3.)
!
!     Recimputation with a integration time of 6000 s instead of 600 s
!     The choice of 10 min is for gusts with respect to 10 min averages. 
!     The choice of 100 min is for an area of 60 km at 10 m/s (more model compatible). 
!
!     P    !  0.10  0.25  0.50  0.75  0.90 
!     ------------------------------------  For an anemometer with 3 s averaging
!     ZUGN !        8.23  7.71  7.26 
!             These numbers apply at 20 m/s
!

ZUGN=7.71_JPRB
ZCZI=0.5_JPRB/12._JPRB
Z1D3=1._JPRB/3._JPRB
ZIPBL=1000._JPRB
ZCON2=_TWO_/3._JPRB
ZCON11=EXP(ZUGN*RKAP)

DO JL=KIDIA,KFDIA
  IF (PBUOM(JL)  <=  _ZERO_) THEN
    ZWST2=_ZERO_
  ELSE
    ZWST2=(PBUOM(JL)*ZIPBL)**ZCON2
  ENDIF
  ZFKLEV(JL)=SQRT(MAX(REPDU2,PUM1(JL,KLEV)**2+PVM1(JL,KLEV)**2+ZWST2))
  PZIDLWV(JL)=_ZERO_
ENDDO

!     ------------------------------------------------------------------

!        2.   COMPUTE HORIZONTAL WIND AND GUTST
!             ---------------------------------

DO JL=KIDIA,KFDIA
  ZNLEV=PGEOM1(JL,KLEV)/RG+PZ0MM(JL)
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

  IF (PZDL(JL)  >  _ZERO_) THEN
    ZPRM10=PSIMS(ZDL*Z10MP/ZNLEV)
    ZPRM1 =PSIMS(ZDL)
    ZPRM0 =PSIMS(ZDL*PZ0MM(JL)/ZNLEV)
  ELSE
    ZPRM10=PSIMU(ZDL*Z10MP/ZNLEV)
    ZPRM1 =PSIMU(ZDL)
    ZPRM0 =PSIMU(ZDL*PZ0MM(JL)/ZNLEV)
  ENDIF


!     AREA AVERAGE OF ABSOLUTE 10 M (TO BE USED FOR GUSTS)

  ZUSTAR=ZFKLEV(JL)*RKAP/(LOG(ZNLEV/PZ0MM(JL))-ZPRM1+ZPRM0)
  ZFF10=(ZUSTAR/RKAP)*(LOG(Z10MP/PZ0MM(JL))-ZPRM10+ZPRM0)

  ZIDL=-ZIPBL*RKAP*PBUOM(JL)/ZUSTAR**3
  PMEAN(JL)=ZFF10
!
! ZUGN1=ZUGN for small PZOMM; The logarithmic term is to correct for irrealistic 
!          results over orography; based on idea that gust should 
!          correpond to logarithmic wind at some height. Results are 
!          not expected to have much value over orography. 
!
  ZUGN1=LOG((ZOROC*ZCON11+PZ0MM(JL))/(ZOROC+PZ0MM(JL)))/RKAP
  IF (ZIDL .GE. 0.) THEN
    PGUST(JL)=ZFF10+ZUSTAR*ZUGN1
  ELSE
    PGUST(JL)=ZFF10+ZUSTAR*ZUGN1*(_ONE_-ZCZI*ZIDL)**Z1D3
    PZIDLWV(JL)=ZIDL  ! NOTE: Only negative values of Zi/L are
                      !       passed to wave model through PZIDLWV 
  ENDIF
  
ENDDO

RETURN
END SUBROUTINE VDFPPGUST
