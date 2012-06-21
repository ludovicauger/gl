SUBROUTINE GNHSIM(KSTART,KPROF,&
                  &POROGL, POROGM,&
                  &PUT1 ,PVT1  ,PTT1  ,PSPD1 ,PSVD1, PREF1,&
                  &PLHU ,PLHV  ,PLNPR,&
                  &PE3Y ,PERR ,PEGHL ,PEGHM ,&
                  &PGSPD1) 
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL      
USE YOMIOPNH , ONLY : LTRAJNH
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SIDPHI   ,TDT      ,BETADT   ,VESL     ,XIDT,&
            &SITLAF  ,SITR     ,NPDVAR
USE YOMDYNA  , ONLY : NVDVAR

#ifdef DOC
!**** *GNHSIM* - Prepare the "Y" non linear term of D3 in elastic dyn.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver.

!**   Interface.
!     ----------
!        *CALL* *GNHSIM(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        POROGL    : x- component of orography gradient
!        POROGM    : y- component of orography gradient
!        PUT1      : x- component of wind "guess"
!        PVT1      : y- component of wind "guess"
!        PTT1      : temperature "guess"
!        PSPD1     : pressure departure "guess"
!        PSVD1     : pseudo vert. divergence "guess"
!        PREF1     : full level pressure "guess"
!        PLHU      : u-half-level wind "guess"
!        PLHV      : v-half-level wind "guess"
!        PLNPR     : log press thickness "guess"
!        PE3Y      : stranger: "Y" (combined 2*Y(0) - Y(9))
!        PERR      : stranger: "reduced" gas constant level 0
!        PEGHL     : stranger:  half-level x- geopotential gradient level 0
!        PEGHM     : stranger:  half-level y- geopotential gradient level 0

!        Output:

!        PGSPD1    : result combination: Y(1) + Y(9) - 2* Y(0)
!                    multiplied by 0.5 * BETA * delta(t) decentralized
!                    if semi-Lagrangian scheme.
!                    pointer MSLB2PD1

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ALADIN documentation on non hydrostatic

!     Author.
!     -------
!        Radmila Bubnova    *CNRM/GMAP - stage *

!     Modifications.
!     --------------
!      Original : 95-02-23
!      Modified : 95-06-09  F90-LD
!      Modified : 96-04-25  by S. Issara (introducing lagged part GNHSIMLAG)
!      Modified : 97-05-27  by R. Bubnova: phasing to AL06
!      Modified : 98-05-22  by D. Cemas  (Lower BC)
!      Modified : 99-02-01  M. Charron : non-hydrostatic
!      Modified : 99-04-08  by R. El Khatib GPGEOTOP
!      Modified : 00-10-02  C. Fischer : move call inside cpg
!      Modified : 01-03-30  P.Smolikova : term Y comp. for diff. variables 
!                            for pseudo vert. divergence (according to NVDVAR)
!     ----------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M :: KPROF
INTEGER_M :: KSTART
REAL_B :: POROGL(NPROMA), POROGM(NPROMA)
REAL_B :: PUT1  (NPROMA,  NFLEVG)
REAL_B :: PVT1  (NPROMA,  NFLEVG)
REAL_B :: PTT1  (NPROMA,  NFLEVG)
REAL_B :: PSPD1 (NPROMA,  NFLEVG)
REAL_B :: PSVD1 (NPROMA,  NFLEVG)
REAL_B :: PREF1 (NPROMA,  NFLEVG)
REAL_B :: PE3Y  (NPROMA,  NFLEVG)
REAL_B :: PERR  (NPROMA,  NFLEVG)
REAL_B :: PEGHL (NPROMA,  NFLEVG)
REAL_B :: PEGHM (NPROMA,  NFLEVG)
REAL_B :: PGSPD1(NPROMA,  NFLEVG)
REAL_B :: PLHU (NPROMA,0:NFLEVG)
REAL_B :: PLHV (NPROMA,0:NFLEVG)
REAL_B :: PLNPR(NPROMA,  NFLEVG)

!     ----------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZGPHL      (NPROMA,0:NFLEVG),    ZGPHM  (NPROMA,0:NFLEVG)
REAL_B :: ZYY        (NPROMA,  NFLEVG)
REAL_B :: ZPPI       (NPROMA) 

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZBDT, ZDELF, ZLVG1

!     ------------------------------------------------------------------

!*       1.    Depth of work, semi-Lagrangian buffers.
!              -----------------------------------------

ZBDT = _HALF_ * TDT * BETADT
IF(LSLAG) THEN
  IF(LTWOTL) THEN
    ZBDT = (_ONE_+VESL) * _HALF_ * TDT * (_ONE_+XIDT)
  ELSE
    ZBDT = (_ONE_+VESL) * _HALF_ * TDT * BETADT
  ENDIF
ENDIF
DO JROF=KSTART,KPROF
  ZGPHL(JROF,NFLEVG) = POROGL(JROF)
  ZGPHM(JROF,NFLEVG) = POROGM(JROF)
ENDDO
!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART,KPROF 
    ZGPHL(JROF,JLEV-1) = PEGHL(JROF,JLEV)
    ZGPHM(JROF,JLEV-1) = PEGHM(JROF,JLEV)
  ENDDO
ENDDO
!
!*          3.    X- term and Y- term
!                 -------------------
DO JLEV=1,NFLEVG
  DO JROF= KSTART,KPROF
    ZDELF  = PLNPR(JROF,JLEV)*PTT1(JROF,JLEV)*PERR(JROF,JLEV)
!* term X at time 1:
    ZLVG1 = ((PLHU(JROF,JLEV)-PUT1(JROF,JLEV))*ZGPHL(JROF,JLEV)&
     &+(PLHV(JROF,JLEV)-PVT1(JROF,JLEV))*ZGPHM(JROF,JLEV)&
     &+(PUT1(JROF,JLEV)-PLHU(JROF,JLEV-1))*ZGPHL(JROF,JLEV-1)&
     &+(PVT1(JROF,JLEV)-PLHV(JROF,JLEV-1))*ZGPHM(JROF,JLEV-1)&
     &)/ZDELF
!* term Y at the time levels 1

!   calculation of p/pi for diff. variables for pressure departure
      IF (NPDVAR==0) THEN
	ZPPI(JROF) = PSPD1(JROF,JLEV)*SITLAF(JLEV) &
         &/PREF1(JROF,JLEV) + _ONE_
      ELSEIF (NPDVAR==1) THEN
        ZPPI(JROF) = PSPD1(JROF,JLEV) + _ONE_
      ELSEIF (NPDVAR==2) THEN
        ZPPI(JROF) = EXP( PSPD1(JROF,JLEV) )
      ENDIF

      IF (NVDVAR==0) THEN
        ZYY(JROF,JLEV) = PSVD1(JROF,JLEV)*&
	 &(SIDPHI(JLEV)/ZDELF - _ONE_)+ ZLVG1
      ELSEIF (NVDVAR==1) THEN
        ZYY(JROF,JLEV) = PSVD1(JROF,JLEV)*&
	 &((PTT1(JROF,JLEV)*SIDPHI(JLEV))/(SITR*ZDELF) - _ONE_)+ ZLVG1
      ELSEIF (NVDVAR==2) THEN
        ZYY(JROF,JLEV) = PSVD1(JROF,JLEV)*(ZPPI(JROF) - _ONE_)+ ZLVG1
      ELSEIF (NVDVAR==3) THEN
        ZYY(JROF,JLEV) = ZLVG1
      ENDIF

!* Semi - implicit combination   Y(1) + Y(9) - 2* Y(0)
!  multiplied by 0.5 * beta * delta(t), decentralized
!  if semi-Lagrangian scheme
    IF(LSLAG) THEN
      ZYY (JROF,JLEV) = ZYY(JROF,JLEV) * ZBDT - PE3Y(JROF,JLEV)
    ELSE
      ZYY (JROF,JLEV) = (ZYY(JROF,JLEV) - PE3Y(JROF,JLEV))*ZBDT
    ENDIF
  ENDDO
ENDDO
!     ------------------------------------------------------------------
!*          4.    Copy result to PB2
!                 -------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART, KPROF
    PGSPD1(JROF,JLEV) = ZYY(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GNHSIM
