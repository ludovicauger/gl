SUBROUTINE VDFPPGUST(KIDIA,KFDIA,KLON,KLEV,&
                    &PUM1  ,PVM1  ,PGEOM1,&
                    &PZ0MM ,PZDL  ,&
                    &PUSTAR,&
! OUTPUTS
                    &PMEAN,PGUST)
!     ------------------------------------------------------------------

!**   *VDFPPCFL* - COMPUTES THE area averaged 10 m wind and the gust


!     A. Beljaars       E.C.M.W.F.    24/02/2000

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
!     *PUSTAR*       FRICTION VELOCITY

!     OUTPUT PARAMETERS (REAL):

!     *PMEAN*        AREA AVERAGED WIND SPEED AT 10 M INTERP. FROM KLEV
!     *PGUST*        WIND GUST AT 10 M


!     METHOD
!     ------

!     UNIVERSAL FUNCTIONS ARE USED TO INTERPOLATE BETWEEN SURF. AND NLEV

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV     ,&
            &RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,&
            &R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE   ,RTICECU
USE YOEVDFS  , ONLY : RCHBA    ,RCHBB    ,RCHBD    ,RCHB23A  ,&
            &RCHBBCD  ,RCHBCD   ,RCHETA   ,RCHETB   ,RCHBHDL  ,&
            &RCDHALF  ,RCDHPI2
USE YOMLUN   , ONLY : NULERR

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
          &PUSTAR(KLON)       ,&
          &PMEAN(KLON)        ,&
          &PGUST(KLON)

!*    LOCAL STORAGE
!     ----- -------

INTEGER_M :: IWIND(KLON)
REAL_B ::    ZFKLEV(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: Z10DNL, Z10M, Z10MP, &
          &ZDL, &
          &ZL, ZNLEV, &
          &ZPRM0, ZPRM1, ZPRM10, ZPRM2,&
          &ZUGN, ZCZI, &
          &Z1D3, ZI, ZIDL, ZFF10


#include "fcvdfs.h"
#include "fcttre.h"

!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------

!     THIS SPECIFIES THE HEIGHT FOR U,V (10 M) 

Z10M=10._JPRB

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
!     ------------------------------------  For an anemometer with s s averaging
!     ZUGN !        6.70  6.05  5.49  
!
!     The stability function is ZUG=ZUGN*( 1+ (0.5/12.)zi/L )^(1./3.)
!

ZUGN=6.70_JPRB
ZCZI=0.5_JPRB/12._JPRB
Z1D3=1._JPRB/3._JPRB
ZI=1000._JPRB

DO JL=KIDIA,KFDIA
  ZFKLEV(JL)=SQRT(PUM1(JL,KLEV)**2+PVM1(JL,KLEV)**2)
ENDDO

!     ------------------------------------------------------------------

!        2.   COMPUTE  WIND COMPONENTS AND TEMPERATURE
!             ----------------------------------------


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

  Z10DNL= (LOG(Z10MP/PZ0MM(JL))-ZPRM10+ZPRM0)&
        &/(LOG(ZNLEV/PZ0MM(JL))-ZPRM1+ZPRM0)
  ZFF10=ZFKLEV(JL)*Z10DNL
  ZIDL=ZDL*ZI/ZNLEV
  IF (ZIDL .GE. 0) THEN
    PGUST(JL)=ZFF10+PUSTAR(JL)*ZUGN
  ELSE
    PGUST(JL)=ZFF10+PUSTAR(JL)*ZUGN*(_ONE_-ZCZI*ZIDL)**Z1D3
  ENDIF
  PMEAN(JL)=ZFF10
ENDDO

RETURN
END SUBROUTINE VDFPPGUST
