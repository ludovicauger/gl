SUBROUTINE NMICOST(PVORDI,PDIVDI,PTDI,PSPDI)

!**** *NMICOST*  - NMI-JC contribution of the cost function in spectral space

!     Purpose.
!     --------
!     EVALUATE THE TERM :dG/dt:2  AND ITS GRADIENT.

!**   Interface.
!     ----------
!        *CALL* *NMICOST(....)

!        Explicit arguments :
!        --------------------
!        PVORDI - vorticity
!        PDIVDI - divergence
!        PTDI   - temperature
!        PSPDI  - surface pressure variable

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-02-15
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen   Adapted for Message Passing
!        Modified : 96-07-25 E.Andersson Fujitsu vectorisation
!        Modified : 99-09-28 G.Mozdzynski Correct surface field(s) contribution
!                                         to cost function when NPRTRV > 1
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NF3D     ,NSMAX    ,NSPEC2   ,NUMP
USE YOMDYN   , ONLY : NLOSP    ,SIPR     ,SITR
USE YOMCOSJC , ONLY : FJCCOST  ,RINCLJC
USE YOMCST   , ONLY : RD       ,RCPD
USE YOMGEM   , ONLY : VAH      ,VDELB
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSP
USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
USE YOMVAR   , ONLY : ALPHAG
USE YOMMP    , ONLY : NPSP     ,MYLEVS


IMPLICIT NONE


REAL_B :: PVORDI(NFLEVL,NSPEC2),PDIVDI(NFLEVL,NSPEC2),&
     &PTDI(NFLEVL,NSPEC2),PSPDI(NSPEC2)

REAL_B :: ZSIPR(NFLEVL)
REAL_B :: ZWKL(NFLEVL,NUMP,3)
REAL_B :: ZWKG(NFLEVG,NUMP,3)
REAL_B :: ZWKS(1,NUMP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGRAV0, IGRAV1, IGRAV2, ILEV, IM, INM, JIR, JLEV, JMLOC, JN

!     LOCAL REAL SCALARS
REAL_B :: ZCO, ZFACT1, ZFACT2, ZFACT3, ZMET, ZSIC


!    -------------------------------------------------------------

!*       1.    CONSTRAINT |dG/dt|2 IN JC.
!              --------------------------


!*       1.1   DEFINE CONSTANTS.
!              -----------------
IGRAV0 = -1
IGRAV1 = IGRAV0+1
IGRAV2 = IGRAV0+2

!*       1.2   COMPUTATION OF |dG/dt|2.
!              ------------------------

DO JLEV=1,NFLEVL
  ILEV=MYLEVS(JLEV)
  ZSIPR(JLEV)=VAH(ILEV)-VAH(ILEV-1) + SIPR*VDELB(ILEV)
ENDDO

IF(NLOSP == 0) THEN
  ZSIC=SIPR
ELSEIF(NLOSP == 1) THEN
  ZSIC=_ONE_/SIPR
ELSE
  ZSIC=_ZERO_
  CALL ABOR1('NMICOST - BAD NLOSP')
ENDIF

ZWKL(:,:,:)=_ZERO_
ZWKS(:,:)=_ZERO_

! -----  VORTICITY, DIVERGENCE, TEMPERATURE, and SURFACE PRESSURE 

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMET=_ONE_+REAL(MIN(1,IM),JPRB)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      IF ((IM == 0.AND.JN <= IGRAV0) .OR.&
       &(IM == 1.AND.JN <= IGRAV1) .OR.&
       &(IM == 2.AND.JN <= IGRAV2)) THEN
        ZCO=_ZERO_
      ELSE
        ZCO=_ONE_
      ENDIF

      INM = NASM0(IM)+(JN-IM)*2+JIR
!OCL NOALIAS
      DO JLEV=1,NFLEVL
        ZFACT1=RLAPIN(JN)*ZSIPR(JLEV)/_TWO_*ALPHAG*ZCO
        ZWKL(JLEV,JMLOC,1)=ZWKL(JLEV,JMLOC,1)-ZMET*ZFACT1*PVORDI(JLEV,INM)**2
        SPVOR(JLEV,INM) =SPVOR(JLEV,INM)-RINCLJC(1)*ZFACT1*PVORDI(JLEV,INM)*2

        ZWKL(JLEV,JMLOC,2)=ZWKL(JLEV,JMLOC,2)-ZMET*ZFACT1*PDIVDI(JLEV,INM)**2
        SPDIV(JLEV,INM) =SPDIV(JLEV,INM)-RINCLJC(2)*ZFACT1*PDIVDI(JLEV,INM)*2

        ZFACT2=RCPD*ZSIPR(JLEV)/SITR/_TWO_*ALPHAG*ZCO
        ZWKL(JLEV,JMLOC,3)=ZWKL(JLEV,JMLOC,3)+ZMET*ZFACT2*PTDI(JLEV,INM)**2
        SPT(JLEV,INM)   =SPT(JLEV,INM)+RINCLJC(3)*ZFACT2*PTDI(JLEV,INM)*2
      ENDDO

      IF (NPSP == 1) THEN
        ZFACT3=RD*SITR*ZSIC/_TWO_*ALPHAG*ZCO
        FJCCOST(NF3D+1,JMLOC)=FJCCOST(NF3D+1,JMLOC)+ZMET*ZFACT3*PSPDI(INM)**2
        ZWKS(1,JMLOC)=FJCCOST(NF3D+1,JMLOC)
        SPSP(INM)  =SPSP(INM)+RINCLJC(NF3D+1)*ZFACT3*PSPDI(INM)*_TWO_
      ENDIF
    ENDDO
  ENDDO
ENDDO

CALL GATHERJCVERT(ZWKL,ZWKG,3,ZWKS,1)

FJCCOST(1:3,:)=FJCCOST(1:3,:)+TRANSPOSE(SUM(ZWKG(:,:,:),DIM=1))
FJCCOST(NF3D+1,:)=ZWKS(1,:)


!    -------------------------------------------------------------

RETURN
END SUBROUTINE NMICOST
