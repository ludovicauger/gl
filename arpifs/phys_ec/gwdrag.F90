!OPTIONS XOPT(HSFUN)
SUBROUTINE GWDRAG( CDCONF,LDFULLIMP &
                 &, KIDIA,KFDIA,KLON,KTDIA,KLEV &
                 &, PTSPHY, KSTEP, KSTART &
                 &, PAPHM1,PAPM1,PGEOM1 &
                 &, PTM1,PUM1,PVM1 &
                 &, PT_T,PU_T,PV_T &
                 &, PHSTD  , PGAMMA, PTHETA, PSIG &
! OUTPUTS
                 &, PUSTRGW,PVSTRGW,PVDISGW,PVOL,PVOM,PTE &
!  FLUX OUTPUTS
                 &, PSTRDU,PSTRDV                              )


!**** *GWDRAG* - DOES THE GRAVITY WAVE PARAMETRIZATION.

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE
!     PROGNOSTIC VARIABLES U,V  AND T DUE TO  VERTICAL TRANSPORTS BY
!     SUBGRIDSCALE OROGRAPHICALLY EXCITED GRAVITY WAVES

!**   INTERFACE.
!     ----------
!          CALLED FROM *CALLPAR*.

!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!          U,V,T AND P AT T-1.

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===

!        *KIDIA*       START POINT
!        *KFDIA*       END POINT
!        *KTDIA*       START OF VERTICAL LOOP
!        *KLON*        NUMBER OF GRID POINTS PER PACKET
!        *KLEV*        NUMBER OF VERTICAL LEVELS
!        *KGL1*        ROW NUMBER FOR PRINTINGS  (UNSUED)
!        *KSTEP*       CURRENT TIME STEP INDEX
!        *KSTART*      FIRST STEP OF THE MODEL
!        *PTSPHY*      TIME STEP OF THE PHYSICS
!        *PHSTD*       STANDARD DEVIATION OF THE SUBGRID SCALE OROGRAPHY
!        *PTHETA*      GEOGRAPHICAL ORIENTATION 
!                      OF THE SUBGRID SCALE OROGRAPHY
!        *PGAMMA*      ANISOTROPY OF THE SUBGRID SCALE OROGRAPHY
!        *PSIG*        MEAN SLOPE OF THE SUBGRID SCALE OROGRAPHY
!        *PAPHM1*      PRESSURE AT HALF LEVELS AT T-1
!        *PAPM1*       PRESSURE AT FULL LEVELS AT T-1
!        *PGEOM1*      GEOPOTENTIAL AT T-1
!        *PTM1*        TEMPERATURE AT T-1
!        *PUM1*        X-VELOCITY COMPONENT AT T-1
!        *PVM1*        Y-VELOCITY COMPONENT AT T-1

!     ==== OUTPUTS ===

!        *PUSTRGW*     SURFACE FLUX OF U-MOMENTUM
!        *PVSTRGW*     SURFACE FLUX OF V-MOMENTUM
!        *PVDISGW*     DISSIPATION OF KINETIC ENERGY 
!        *PVOM*        TENDENCY OF U-COMP. OF WIND 
!        *PVOL*        TENDENCY OF V-COMP. OF WIND
!        *PTE*         TEMPERATURE TENDENCY    
!        *PSTRDU*      FLUX OF U-MOMENTUM
!        *PSTRDV*      FLUX OF V-MOMENTUM

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!          THE SCHEME CONSISTS OF THREE PARTS,THE CALCULATION OF LOWLEVEL
!         DRAG DUE TO WAKE EFFECTS OF THE SUBGRID OROGRAPHY,THE GRAVITY 
!         WAVE STRESS AND THE STRESS PROFILE IN THE VERTICAL.
!         THE STRESS IS COMPUTED USING A LOW-LEVEL WIND,STATIC STABILITY
!         AND  SUBGRID OROGRAPHIC PARAMETERS.THESE ARE THE STANDARD 
!         DEVIATION OF THE HEIGHT,THE ANGLE RELATIVE TO EAST, THE
!         ANISOTROPY,AND THE SLOPE.
!         A WAVE RICHARDSON NUMBER IS COMPUTED AT EACH LEVEL AND BY
!         REQUIRING THAT ITS VALUE IS NEVER LESS THAN A CRITICAL ONE
!         A VALUE OF STRESS IS DETERMINED AT EACH MODEL LEVEL.
!         THE CRITICAL FROUDE NUMBER OF THE FLOW DETERMINES THE DEPTH OF
!         THE LOWLEVEL DRAG.  

!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------
!         SEE MODEL DOCUMENTATION

!        SEE ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S."

!     AUTHOR.
!     -------
!     M.MILLER + B.RITTER   E.C.M.W.F.     15/06/86.

!     MODIFICATIONS.
!     --------------
!     REVISED BY MARTIN MILLER   E.C.M.W.F.   22/03/89.
!     NEW VERSION MARTIN MILLER  E.C.M.W.F.   1993
!     CODED FOR IFS BY F.LOTT    E.C.M.W.F.   22/11/93
!     D.Salmond (15-10-01) FULLIMP mods
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RCPD
USE YOEGWD   , ONLY : GKDRAG   ,GKWAKE  ,NGWDLIM,GTENLIM
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPDRAG


IMPLICIT NONE

CHARACTER*1 CDCONF
LOGICAL LDFULLIMP

!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KSTART
INTEGER_M :: KSTEP
INTEGER_M :: KTDIA

!     DUMMY LOGICAL SCALARS

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY



!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------


REAL_B ::  PTE(KLON,KLEV),PVOL(KLON,KLEV),PVOM(KLON,KLEV)
REAL_B ::  PUM1(KLON,KLEV),&
      &PVM1(KLON,KLEV),&
      &PTM1(KLON,KLEV),&
      &PU_T(KLON,KLEV),&
      &PV_T(KLON,KLEV),&
      &PT_T(KLON,KLEV),&
      &PUSTRGW(KLON),&
      &PVSTRGW(KLON),&
      &PVDISGW(KLON),&
      &PHSTD(KLON),&
      &PGAMMA(KLON),&
      &PTHETA(KLON),&
      &PSIG(KLON),&
      &PGEOM1(KLON,KLEV),&
      &PAPM1(KLON,KLEV),&
      &PAPHM1(KLON,KLEV+1)

REAL_B ::  PSTRDU(KLON,KLEV+1) , PSTRDV(KLON,KLEV+1)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------
INTEGER_M ::  ISECT(KLON),&
         &ICRIT(KLON),&
         &IKCRITH(KLON),&
         &IKENVH(KLON),&
         &IKNU(KLON),&
         &IKNU2(KLON),&
         &IKHLIM(KLON)

INTEGER_M :: IDX(KLON)

LOGICAL LLGWD(KLON)

REAL_B ::   ZTAU(KLON,KLEV+1),&
       &ZSTAB(KLON,KLEV+1),&
       &ZDZ2(KLON,KLEV),&
       &ZVPH(KLON,KLEV+1),&
       &ZRHO(KLON,KLEV+1),&
       &ZRI(KLON,KLEV+1),&
       &ZPSI(KLON,KLEV+1),&
       &ZVPF(KLON,KLEV),&
       &ZHCRIT(KLON,KLEV),&
       &ZNCRIT(KLON,KLEV),&
       &ZZDEP(KLON,KLEV),&
       &ZDP(KLON,KLEV)
REAL_B ::   ZDUDT(KLON),&
       &ZDVDT(KLON),&
       &ZDTDT(KLON),&
       &ZDEDT(KLON),&
       &ZVIDIS(KLON),&
       &ZULOW(KLON),&
       &ZVLOW(KLON),&
       &ZNORM(KLON),&
       &ZNU(KLON),&
       &ZD1(KLON),&
       &ZD2(KLON),&
       &ZDMOD(KLON)

REAL_B :: ZUEA(KLON,KLEV),ZVEA(KLON,KLEV)

REAL_B :: ZDUT(KLEV+1),ZDVT(KLEV+1),ZDTT(KLEV+1)

REAL_B ::  ZUM1(KLON,KLEV),ZVM1(KLON,KLEV),ZTM1(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEVP1, ILONS, JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZABSV, ZB, ZBET, ZBLOCK, ZC, ZCONB, ZCONS1,&
          &ZCS, ZDELP, ZDIAGT, ZDIS, ZEFF, ZGDPH, ZKDRAG, &
          &ZRATIO, ZRTMST, ZSS, ZSTD, ZTEMP, ZTMST, &
          &ZUST, ZVST, ZZD1



!*************************************************************

!     ------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------


ILONS=KFDIA-KIDIA+1
!     ------------------------------------------------------------------

!*         1.1   COMPUTATIONAL CONSTANTS
!                -----------------------


ZTMST=PTSPHY
ZRTMST=_ONE_/ZTMST
IF(KSTEP == KSTART) THEN
  ZDIAGT=ZTMST
ELSE
  ZDIAGT=_HALF_*ZTMST
ENDIF
ZCONS1=_ONE_/(RG*ZTMST)

ZBLOCK=_ZERO_

!       SELECT POINTS FOR SCHEME TO OPERATE(SGS OROG >50METRES)  ****

DO JL=KIDIA,KFDIA
  IF (PHSTD(JL) > 50._JPRB) THEN
    LLGWD(JL)=.TRUE.
  ELSE
    LLGWD(JL)=.FALSE.
  ENDIF
ENDDO

!       Constant for surface stress

IF (LPHYLIN) THEN
  ZKDRAG=RLPDRAG
ELSE
  ZKDRAG=GKDRAG
ENDIF

!     ------------------------------------------------------------------


!     ------------------------------------------------------------------

!*         1.4   SAVING PROGNOSTIC VARIABLES
!                ---------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZUEA(JL,JK)=PVOM(JL,JK)
    ZVEA(JL,JK)=PVOL(JL,JK)
  ENDDO
ENDDO

IF(LDFULLIMP.AND.CDCONF.EQ.'T')THEN
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZUM1(JL,JK)=PU_T(JL,JK)
      ZVM1(JL,JK)=PV_T(JL,JK)
      ZTM1(JL,JK)=PT_T(JL,JK)
    ENDDO
  ENDDO
ELSE
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZUM1(JL,JK)=PUM1(JL,JK)
      ZVM1(JL,JK)=PVM1(JL,JK)
      ZTM1(JL,JK)=PTM1(JL,JK)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*         2.     PRECOMPUTE BASIC STATE VARIABLES.
!*                ---------- ----- ----- ----------




CALL GWSETUP &
     &( KIDIA , KFDIA , KLON   , KTDIA, KLEV , LLGWD &
     &, IKCRITH, ICRIT &
     &, IKENVH,IKNU,IKNU2 &
     &, PAPHM1, PAPM1 , PUM1   , PVM1 , PTM1 , PGEOM1, PHSTD &
     &, ZRHO  , ZRI   , ZSTAB  , ZTAU , ZVPH , ZPSI , ZZDEP &
     &, ZULOW , ZVLOW &
     &, PTHETA , PGAMMA,ZNU  ,ZD1  , ZD2, ZDMOD )



!***********************************************************


!*         3.      COMPUTE THE SURFACE GRAVITY WAVE STRESS


DO JL=KIDIA,KFDIA
  IF(LLGWD(JL)) THEN
    ZSTD=PHSTD(JL)
    ZEFF=MAX(_ZERO_,_TWO_*ZSTD-ZBLOCK)
    ZTAU(JL,KLEV+1)=ZKDRAG*ZRHO(JL,KLEV+1)*PSIG(JL)*ZEFF**2 &
     &/4._JPRB/ZSTD*ZVPH(JL,KLEV+1)*ZDMOD(JL)*SQRT(ZSTAB(JL,KLEV+1))
  ELSE
    ZTAU(JL,KLEV+1)=_ZERO_
  ENDIF

ENDDO


!*         4.      COMPUTE STRESS PROFILE.
!*                 ------- ------ --------



CALL GWPROFIL &
       &( KIDIA ,  KFDIA , KLON  , KTDIA , KLEV &
       &, LLGWD &
       &, IKCRITH, ICRIT , IKENVH, IKNU &
       &, IKNU2  , PAPHM1, ZRHO  , ZSTAB , ZVPH &
       &, ZRI    , ZTAU  , ZDMOD , PSIG  , PHSTD)


!*         5.      COMPUTE TENDENCIES.
!*                 -------------------



DO JL=KIDIA,KFDIA
  ZVIDIS(JL)=_ZERO_
  ZDUDT(JL)=_ZERO_
  ZDVDT(JL)=_ZERO_
  ZDTDT(JL)=_ZERO_
ENDDO

ILEVP1=KLEV+1

!     COMPUTES AND ADDS THE LOWLEVEL DRAG TENDENCIES TO THE GWD ONES 
!     LOWLEVEL CALCULATION IN PARTLY IMPLICIT FORM

DO JK=1,KLEV



!OCL  VCT(CEX)
  DO JL=KIDIA,KFDIA
    IF(LLGWD(JL)) THEN
      ZDELP=PAPHM1(JL,JK+1)-PAPHM1(JL,JK)
      ZTEMP  =-RG*(ZTAU(JL,JK+1)-ZTAU(JL,JK))/(ZVPH(JL,ILEVP1)*ZDELP)
      ZDUDT(JL)=(ZULOW(JL)*ZD1(JL)-ZVLOW(JL)*ZD2(JL))*ZTEMP/ZDMOD(JL)
      ZDVDT(JL)=(ZVLOW(JL)*ZD1(JL)+ZULOW(JL)*ZD2(JL))*ZTEMP/ZDMOD(JL)

!LIMIT THE WIND TENDENCIES IN THE STRATOSPHERE
      IF(JK < NGWDLIM) THEN
        ZDUDT(JL)=SIGN(MIN(ABS(ZDUDT(JL)),GTENLIM),ZDUDT(JL))
        ZDVDT(JL)=SIGN(MIN(ABS(ZDVDT(JL)),GTENLIM),ZDUDT(JL))
      ENDIF

      IF(JK >= IKENVH(JL)) THEN
        ZB    =_ONE_-0.18_JPRB*PGAMMA(JL)-0.04_JPRB*PGAMMA(JL)**2
        ZC    =0.48_JPRB*PGAMMA(JL)+0.3_JPRB*PGAMMA(JL)**2
        ZCS   =COS(ZPSI(JL,JK))**2
        ZSS   =_ONE_-ZCS
        ZCONB =ZTMST*GKWAKE*PSIG(JL)/(_TWO_*PHSTD(JL))
        ZABSV =_HALF_*SQRT(PUM1(JL,JK)**2+PVM1(JL,JK)**2)
        ZZD1  =ZB*ZCS+ZC*ZSS
        ZRATIO=(ZCS+PGAMMA(JL)*ZSS)/(PGAMMA(JL)*ZCS+ZSS)
        ZBET  =MAX(_ZERO_,_TWO_-_ONE_/ZRATIO)*ZCONB*ZZDEP(JL,JK)*ZZD1*ZABSV
        ZDUDT(JL)=-ZUM1(JL,JK)/ZTMST-PVOM(JL,JK)
        ZDVDT(JL)=-ZVM1(JL,JK)/ZTMST-PVOL(JL,JK)
        ZDUDT(JL)=ZDUDT(JL)*(ZBET/(_ONE_+ZBET))
        ZDVDT(JL)=ZDVDT(JL)*(ZBET/(_ONE_+ZBET))
      ENDIF

      PVOM(JL,JK)=PVOM(JL,JK)+ZDUDT(JL)
      PVOL(JL,JK)=PVOL(JL,JK)+ZDVDT(JL)
      ZUST=PUM1(JL,JK)+ZTMST*ZDUDT(JL)
      ZVST=PVM1(JL,JK)+ZTMST*ZDVDT(JL)
      ZDIS=_HALF_*(ZUM1(JL,JK)**2+ZVM1(JL,JK)**2-ZUST**2-ZVST**2)
      ZDEDT(JL) =ZDIS/ZTMST
      ZVIDIS(JL)=ZVIDIS(JL)+ZDIS*ZDELP
      ZDTDT(JL) =ZDEDT(JL)/RCPD
      PTE(JL,JK)=PTE(JL,JK)+ZDTDT(JL)
    ENDIF
  ENDDO

ENDDO
!**
!**     5.3     UPDATE STRESS COMPONENTS AND DISSIPATION
!**
DO JL=KIDIA,KFDIA
  PUSTRGW(JL)=_ZERO_
  PVSTRGW(JL)=_ZERO_
  PVDISGW(JL)=_ZERO_
ENDDO

DO JL=KIDIA,KFDIA
  IF(LLGWD(JL)) THEN
    PVDISGW(JL)=ZCONS1*ZVIDIS(JL)
  ENDIF
ENDDO



!*******************************************************************


!     ------------------------------------------------------------------

!*         5.5    FLUX COMPUTATIONS
!                 --------- -------


DO JL=KIDIA,KFDIA
  PSTRDU(JL,1)=_ZERO_
  PSTRDV(JL,1)=_ZERO_
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZGDPH=-RG  /(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))
    PSTRDU(JL,JK+1)=(PVOM(JL,JK)-ZUEA(JL,JK))/ZGDPH + PSTRDU(JL,JK)
    PSTRDV(JL,JK+1)=(PVOL(JL,JK)-ZVEA(JL,JK))/ZGDPH + PSTRDV(JL,JK)
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  PUSTRGW(JL)=PSTRDU(JL,KLEV+1)
  PVSTRGW(JL)=PSTRDV(JL,KLEV+1)
ENDDO



!     ------------------------------------------------------------------

!     Possible problem: dT/dt does not appear anymore in the GWD code,
!       but is accounted for in new CPTEND, CPUTQY

RETURN
END SUBROUTINE GWDRAG
