!OPTIONS XOPT(HSFUN)
SUBROUTINE VDFDPBL(KIDIA,KFDIA,KLON,KLEV,&
                   &PUM1,PVM1,PTM1,PQM1,PGEOM1,&
                   &PKMFL,PKHFL,PKQFL,PDHPBL)
!     ------------------------------------------------------------------

!**   *VDFDPBL* - VDFDPBL (Diagnostic PBL height) determines  
!                 PBL height for diagnostic purposes only


!     A.C.M. BELJAARS       E.C.M.W.F.    17/02/1998.

!     PURPOSE
!     -------

!     Determine PBL height

!     INTERFACE
!     ---------

!     *VDFDPBL* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET



!     INPUT PARAMETERS (REAL):

!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PKMFL*        KINEMATIC MOMENTUM FLUX                
!     *PKHFL*        KINEMATIC HEAT FLUX                    
!     *PKQFL*        KINEMATIC MOISTURE FLUX           


!     OUTPUT PARAMETERS (REAL):

!     *PDHPBL*        Boundary layer height                  m


!     METHOD
!     ------

!     Troen and Mahrt method using bulk Richardson criterion
!     (see documentation)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RCPD     ,RETV
USE YOEVDF   , ONLY : REPDU2   ,REPUST


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON



REAL_B ::      PUM1(KLON,KLEV) ,PVM1(KLON,KLEV)   , PTM1(KLON,KLEV),&
          &PQM1(KLON,KLEV) ,PGEOM1(KLON,KLEV)
REAL_B ::      PKMFL(KLON)     ,PKHFL(KLON)        ,PKQFL(KLON)
REAL_B ::      PDHPBL(KLON)

!*            LOCAL STORAGE
!             ----- -------

LOGICAL LLDONE(KLON)
REAL_B ::    ZRI(KLON),ZDU2(KLON),ZUST(KLON),&
        &ZSVBOT(KLON),ZSVBOTP(KLON),ZSVINC(KLON),ZKHVFL(KLON),&
        &ZWS(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEVM1, ITOT, JIT, JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZBUST, ZCONS13, ZCONS14, ZCONS15, ZDRORO,&
          &ZEPS, ZPAR, ZPAR1, ZPARZI, ZRICRI, ZRILEV, &
          &ZSV



!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------

ZPAR   = 8.5_JPRB
ZPAR1  = 0.6_JPRB
ZCONS14= RCPD*ZPAR
ZCONS15= ZPAR1*RG
ZEPS   = 1.E-10_JPRB
ZBUST  = 100._JPRB
ZRICRI = 0.25_JPRB
ZPARZI = 1000._JPRB
ZEPS   = _HALF_*RCPD

ZCONS13=_ONE_/3._JPRB

ILEVM1 = KLEV-1

!        1.    PREPARE SURFACE PARAMETERS
!              ------- ------- ----------

DO JL=KIDIA,KFDIA
  ZUST(JL)=MAX(SQRT(PKMFL(JL)),REPUST)
  ZKHVFL(JL)=PKHFL(JL)+RETV*PTM1(JL,KLEV)*PKQFL(JL)
  ZSVBOT(JL)=RCPD*PTM1(JL,KLEV)*(_ONE_+RETV*PQM1(JL,KLEV))+PGEOM1(JL,KLEV)
  PDHPBL(JL)=ZPARZI
ENDDO

!        2.    DO 1 OR 2 ITERATIONS ON PBL HEIGHT
!              -- - -- - ---------- -- --- ------

!*************************************
DO JIT=1,2
!*************************************

!        2.1   UPDATE VELOCITY SCALE AND EXCESS TEMPERATURE
!              ------ -------- ----- --- ------ -----------

  DO JL=KIDIA,KFDIA
    LLDONE(JL)=.FALSE.
    ZRI(JL)=_ZERO_
    IF (ZKHVFL(JL)  <  _ZERO_) THEN
      ZWS(JL)=(ZUST(JL)**3 &
       &-ZCONS15*ZKHVFL(JL)*PDHPBL(JL)/PTM1(JL,KLEV))**ZCONS13
      ZSVINC(JL)=-ZCONS14*ZKHVFL(JL)/ZWS(JL)
    ELSE
      ZWS(JL)=ZUST(JL)
      ZSVINC(JL)=_ZERO_
    ENDIF
    ZSVBOTP(JL)=ZSVBOT(JL)+ZSVINC(JL)+ZEPS
  ENDDO

!        2.2    VERTICAL SCAN TO DETERMINE MIXED LAYER DEPTH
!               -------- ---- -- --------- ----- ----- -----

!***
  DO JK=ILEVM1,1,-1
!***

    ITOT=KFDIA-KIDIA+1
    DO JL=KIDIA,KFDIA
      IF (.NOT. LLDONE(JL)) THEN
        ZSV=RCPD*PTM1(JL,JK)*(_ONE_+RETV*PQM1(JL,JK))+PGEOM1(JL,JK)
        ZDU2(JL)=MAX(REPDU2, (PUM1(JL,JK)-PUM1(JL,KLEV))**2 &
         &+(PVM1(JL,JK)-PVM1(JL,KLEV))**2 &
         &+ZBUST*ZUST(JL)**2 )
        ZDRORO=_TWO_*(ZSV-ZSVBOTP(JL))&
         &/(ZSV+ZSVBOT(JL)-PGEOM1(JL,JK)-PGEOM1(JL,KLEV))
        ZRILEV=(PGEOM1(JL,JK)-PGEOM1(JL,KLEV))*ZDRORO/ZDU2(JL)
        IF (ZRILEV  >  ZRICRI) THEN
          PDHPBL(JL)=( (ZRILEV-ZRICRI)*PGEOM1(JL,JK+1)&
           &+(ZRICRI-ZRI(JL))*PGEOM1(JL,JK) )/&
           &((ZRILEV-ZRI(JL))*RG)
          LLDONE(JL)=.TRUE.
          ITOT=ITOT-1
        ELSE
          ZRI(JL)=ZRILEV
        ENDIF
      ELSE
        ITOT=ITOT-1
      ENDIF
    ENDDO
    IF (ITOT  <=  0) EXIT
!***
  ENDDO
!***

!*************************************
ENDDO
!*************************************

RETURN
END SUBROUTINE VDFDPBL
