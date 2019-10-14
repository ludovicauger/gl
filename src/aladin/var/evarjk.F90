SUBROUTINE EVARJK(YDGEOMETRY,YDDIMF,YDSP)

!**** *SUEJK*  - Evaluate the Jk cost function and its gradient

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUEJK

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See purpose above

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        Vincent Guidard & Claude Fischer *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original :    01-Apr-2004
!        B Chapnik: 03-Jun-08 Modulation of JK wrt level and paramater
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!                               O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIMF  , ONLY : TDIMF
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YOMMP0   , ONLY : MYSETB
USE YEMJK    , ONLY : ZALPHAK, ALPHAKP,&
& FJKNORM2 ,FJKNORM3 ,VAJKGRASP  ,VAJKGRAVOR,VAJKGRADIV ,&
& VAJKGRAT,VAJKGRAQ,SPJKINSP,SPJKINVOR ,SPJKINDIV,SPJKINT,SPJKINQ
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(TDIMF)    ,INTENT(INOUT)   :: YDDIMF
TYPE(SPECTRAL_FIELD), INTENT(IN)  :: YDSP
REAL(KIND=JPRB) :: ZSPOR(YDGEOMETRY%YRDIM%NSPEC2)      , ZSP (YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZVOR(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2), ZDIV(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZT  (YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2), ZQ  (YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2)

REAL(KIND=JPRB) :: ZJK2(YDDIMF%NFD2D), ZJK1(YDGEOMETRY%YRDIMV%NFLEVL)
REAL(KIND=JPRB) :: ZJK3(YDGEOMETRY%YRDIMV%NFLEVL,YDDIMF%NS3D)
REAL(KIND=JPRB) :: ZSUMJK(YDGEOMETRY%YRDIM%NUMP)

REAL(KIND=JPRB) ::  ZFM, ZTOTALJK
INTEGER(KIND=JPIM) ::  J, JK, JMLOC, IM, IN, IK ,JN, INM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fkstar.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVARJK',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE( &
 & NFD2D=>YDDIMF%NFD2D, NS3D=>YDDIMF%NS3D, &
 & NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, NMSMAX=>YDDIM%NMSMAX, &
 & NSMAX=>YDDIM%NSMAX, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NPSP=>YDMP%NPSP, NBSETSP=>YDMP%NBSETSP)
!     ------------------------------------------------------------------

ZVOR = 0.0_JPRB
ZDIV = 0.0_JPRB
ZT   = 0.0_JPRB
ZQ   = 0.0_JPRB
ZSP  = 0.0_JPRB
ZSPOR= 0.0_JPRB

!     ------------------------------------------------------------------

!*       1.    EVALUATE Jk cost function and its gradient
!              ------------------------------------------
! result = xb - xAA + dx
IF(NPSP == 1) THEN
  IF (MYSETB  ==  NBSETSP) THEN
    DO J=1,NSPEC2
      ZSP(J)= SPJKINSP(J) + YDSP%SP(J)
    ENDDO
  ENDIF
ENDIF

DO J=1,NSPEC2
  DO JK=1,NFLEVL
    ZVOR(JK,J) = SPJKINVOR(JK,J) + YDSP%VOR(JK,J)
    ZDIV(JK,J) = SPJKINDIV(JK,J) + YDSP%DIV(JK,J)
    ZT  (JK,J) = SPJKINT(JK,J) + YDSP%T(JK,J)
    ZQ  (JK,J) = SPJKINQ(JK,J) + YDSP%Q(JK,J)
  ENDDO
ENDDO

!remain dry
!ZQ= 0.0_JPRB (useless ->controled by ALPHAQ)
!------------------------------------------------------------------
!     3D/2D contributions

ZSUMJK(:) = 0.0_JPRB
DO JMLOC = 1, NUMP
  ZJK3 (:,:) = 0.0_JPRB
  ZJK2 (:)   = 0.0_JPRB
  ZJK1 (:)   = 0.0_JPRB
  IM = YDGEOMETRY%YRLAP%MYMS(JMLOC)
  DO JN=0,YDGEOMETRY%YRELAP%NCPL4M(IM)-1
    INM=YDGEOMETRY%YRELAP%NESM0(IM)+JN
    IN = INT(JN/4)
    ZFM = REAL(2**MIN(1,IM),JPRB)*REAL(2**MIN(1,IN),JPRB)
    IK = FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JK = 1, NFLEVL
! vorticity
      ZJK3(JK,1) = ZJK3(JK,1)&
       & + ZALPHAK(JK,1)*FJKNORM3(JK,IK,1)*ZVOR(JK,INM)**2
      VAJKGRAVOR(JK,INM) = ZALPHAK(JK,1)*2*FJKNORM3(JK,IK,1)*ZVOR(JK,INM)*2.0_JPRB *&
       & FALTSEL(JK,1)
! divergence
      ZJK3(JK,2) = ZJK3(JK,2)&
       & + ZALPHAK(JK,2)*FJKNORM3(JK,IK,2)*ZDIV(JK,INM)**2
      VAJKGRADIV(JK,INM) = ZALPHAK(JK,2)*2*FJKNORM3(JK,IK,2)*ZDIV(JK,INM)*2.0_JPRB *&
       & FALTSEL(JK,2)
! temperature
      ZJK3(JK,3) = ZJK3(JK,3)&
       & + ZALPHAK(JK,3)*FJKNORM3(JK,IK,3)*ZT(JK,INM)**2
      VAJKGRAT(JK,INM) = ZALPHAK(JK,3)*2*FJKNORM3(JK,IK,3)*ZT(JK,INM)*2.0_JPRB *&
       & FALTSEL(JK,3)
! humidity
      ZJK3(JK,4) = ZJK3(JK,4)&
       & + ZALPHAK(JK,4)*FJKNORM3(JK,IK,4)*ZQ(JK,INM)**2
      VAJKGRAQ(JK,INM) = ZALPHAK(JK,4)*2*FJKNORM3(JK,IK,4)*ZQ(JK,INM)*2.0_JPRB *&
       & FALTSEL(JK,4)
    ENDDO
! surface pressure
    IF (MYSETB  ==  NBSETSP) THEN
      ZJK2(1) = ZJK2(1)&
       & + ALPHAKP*FJKNORM2(IK,1)*ZSP(INM)**2
      VAJKGRASP(INM) = ALPHAKP*2*FJKNORM2(IK,1)*ZSP(INM)*2.0_JPRB * FSURSEL(1)
    ENDIF
  ENDDO

  DO JK = 1, NFLEVL
    FSPALT(JK,1,JMLOC)= FSPALT(JK,1,JMLOC)+ ZJK3(JK,1)
    FSPALT(JK,2,JMLOC)= FSPALT(JK,2,JMLOC)+ ZJK3(JK,2)
    FSPALT(JK,3,JMLOC)= FSPALT(JK,3,JMLOC)+ ZJK3(JK,3)
    FSPALT(JK,4,JMLOC)= FSPALT(JK,4,JMLOC)+ ZJK3(JK,4)
  ENDDO
  FSPSUR(1,JMLOC)     = FSPSUR(1,JMLOC)   + ZJK2(1)
  ZSUMJK(JMLOC) = SUM(ZJK3(:,:)) + SUM(ZJK2(:))
  WRITE(NULOUT,*) 'EVARJK: JMLOC,SUM(ZJK3(:,:)),SUM(ZJK2(:))',&
    & JMLOC,SUM(ZJK3(:,:)),SUM(ZJK2(:))
ENDDO

ZTOTALJK = SUM(ZSUMJK(:))

WRITE(NULOUT,*) ' Value of the Jk cost function = ',ZTOTALJK

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EVARJK',1,ZHOOK_HANDLE)
END SUBROUTINE EVARJK
