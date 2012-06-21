SUBROUTINE SIMREL(KINDIC,KN,PX,PF,PG,KITER)

!**** *SIMREL*

!     PURPOSE.
!     --------

!       External of the minimisation routine *M1GC2* : calculates the function
!     and its gradient.

!**   INTERFACE.
!     ----------

!     *CALL* *SIMREL(KINDIC,KN,PX,PF,PG.KITER)*

!         *KINDIC* - Unused
!         *KN*     - Size of the argument (input)
!         *PX*     - Argument (input)
!         *PF*     - Value of the function
!         *PG*     - Value of the gradient
!         *KITER*  - iteration index

!     METHOD.
!     -------

!       Transforms into grid point , calculates over the grid the quadratic
!     function and its derivatives, then returns to spectral coefficients.

!     EXTERNALS.
!     ----------

!           SPREORD
!           REESPE
!           SPEREE
!           ESPERAD
!           ESPEREE

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!         Modified (93-08-26) by Y.Bouteloup : New cost function
!                                              Controled by LNEWORO
!         Modified by R. EL Khatib : 94-03-08 comdecks YOMCLA and PTRSPOR
!         Modified by P. Le Moigne : 95-01-18 new cost function
!                                             controled by LNEWORO2
!         Modified by L.Isaksen    : 95-06-06 Reordering of spectral arrays
!         Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout
!         Modified by P. Le Moigne : 95-11-27 No reordering of spectral arrays
!                                    in LAM case.
!         Modified by F. Bouttier  : 96-05-30 add KITER argument
!         Modified by D. Giard     : 97-12-15 , call to EREESPESM
!         Modified by P. Le Moigne : 98-01-26 , call to ESPERAD instead
!                                    of EREESPESM
!         Modified by D. Giard     : 98-01-30 , reordering of spectral arrays
!         98-03-17: R. EL KHATIB : SPREORD
!         Modified by P. Le Moigne : 98-09-29 , minimization parallelized.
!         Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of one dummy argument in 'CALL SPEREESM'.
!         Modified : 99-06-22 P.Marguinaud,Y.Moudden, modified envelope 
!         Modified : 99-09-21 V. Ivanovici, modified envelope for ALADIN
!         Modified : 99-11-17 D. Giard, new spectral transforms
!         Modified : 00-09-15 D. Giard, message passing
!         Modified : 01-03-08 S. Alexandru, management of the extension zone
!         Modified : 01-11-23 D. Giard, clean call to ESPERAD
!         C. Fischer:03-04-07 implement control_vector type

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NSEFRE   ,NSPEC2   ,NSMAX    ,NMSMAX
USE PTRSPOR  , ONLY : XREV     ,XPDS     ,XENM     ,XPDE     ,XEXT
USE YOMCLA   , ONLY : HDIM     ,QPOWER   ,QCONST   ,LNEWORO  ,&
           &LNEWORO2 ,LNEWORO3 
USE YOMLEG   , ONLY : RW
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NTSTAGP  ,NGPTOT
USE YOMCT0   , ONLY : LELAM
USE YOMLAP   , ONLY : NSPINDX  ,NASN0
USE YEMLAP   , ONLY : NESM0    ,NCPL4M  ,NCPLN
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KINDIC
INTEGER_M :: KN
INTEGER_M, INTENT(IN) :: KITER

!     DUMMY REAL SCALARS
REAL_B :: PF

TYPE(control_vector), INTENT(INOUT)  :: PX
TYPE(control_vector), INTENT(OUT)    :: PG

REAL_B :: ZS(NGPTOT)
REAL_B :: ZX1(NSPEC2),ZG1(NSPEC2)
REAL_B :: ZPX(NSEFRE),ZPG(NSEFRE)

INTEGER_M :: IADL(NDGLG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADR, J, JI, JK, JM, JN

!     LOCAL REAL SCALARS
REAL_B :: ZCST, ZDF, ZDS, ZW

!     ------------------------------------------------------------------

!*    1. SPECTRAL - GRID POINT TRANSFORM OF THE ARGUMENT
!        -----------------------------------------------

IF (LELAM) THEN
  IADL(1:NDGLG)=NTSTAGP(1:NDGLG)-1
ELSE
  IADL(1:NDGLG)=NSTAGP(1:NDGLG)-1
ENDIF  

!cf: the simple assignment should be enough, since 923 is monoprocessor,
! but there is a call abort in assign_cv_ar for the (global) case ...
! Anyhow, I keep the simple way, hoping that SIZE(zpx)==px%nsizel here.
! The alternative way (via allgather_ctlvec) can be found in aplm1g.
ZPX=PX

!cf: this reordering business is just crazy !! why do they do this ?
! I skip this code, it is very likely to be useless
IF (LELAM) THEN
!  DO J=1,NSEFRE
!    ZX1(NSPINDX(J))=ZPX(J)
!  ENDDO
  ZX1(:)=ZPX(:)
  CALL ESPEREE(1,1,ZX1,ZS)
ELSE
!  CALL SPREORD(1,ZPX,ZX1,.TRUE.)
  ZX1(:)=ZPX(:)
  CALL SPEREE(1,1,ZX1,ZS)
ENDIF

!     ------------------------------------------------------------------

!*    2. CALCULATION OF THE FUNCTION AND ITS GRADIENT.
!        ---------------------------------------------

PF=_ZERO_

IF (LNEWORO) THEN
  DO JK=1,NDGLG
    ZW=RW(JK)/REAL(NLOENG(JK),JPRB)
    DO JI=1,NLOENG(JK)
      IADR=JI+IADL(JK)
      ZDF=(ABS(ZS(IADR)-XREV(IADR))/HDIM)**XPDS(IADR)
      ZDS=XPDS(IADR)*(ZS(IADR)-XREV(IADR))*&
       &(ABS(ZS(IADR)-XREV(IADR))/HDIM)**(XPDS(IADR)-_TWO_)/HDIM**2
      PF=PF+XEXT(JI,JK)*ZW*ZDF
      ZS(IADR)=XEXT(JI,JK)*ZDS
    ENDDO
  ENDDO

ELSEIF (LNEWORO2) THEN
  ZCST=QCONST**QPOWER
  DO JK=1,NDGLG
    ZW=RW(JK)/REAL(NLOENG(JK),JPRB)
    DO JI=1,NLOENG(JK)
      IADR=JI+IADL(JK)
      ZDF=XPDS(IADR)*(ZS(IADR)-XREV(IADR))**2 &
        &+ZCST*ABS(ZS(IADR)-XREV(IADR))**QPOWER
      ZDS=_TWO_*XPDS(IADR)*(ZS(IADR)-XREV(IADR))&
        &+ZCST*QPOWER*(ZS(IADR)-XREV(IADR))&
             &*ABS(ZS(IADR)-XREV(IADR))**(QPOWER-_TWO_)
      PF=PF+XEXT(JI,JK)*ZW*ZDF
      ZS(IADR)=XEXT(JI,JK)*ZDS
    ENDDO
  ENDDO

ELSE
  DO JK=1,NDGLG
    ZW=RW(JK)/REAL(NLOENG(JK),JPRB)
    DO JI=1,NLOENG(JK)
      IADR=JI+IADL(JK)
      ZDF=XPDS(IADR)*(ZS(IADR)-XREV(IADR))**2
      ZDS=_TWO_*XPDS(IADR)*(ZS(IADR)-XREV(IADR))
      PF=PF+XEXT(JI,JK)*ZW*ZDF
      ZS(IADR)=XEXT(JI,JK)*ZDS
    ENDDO
  ENDDO
ENDIF

IF (LELAM) THEN
  DO JK=1,NDGLG
    ZW=RW(JK)/REAL(NLOENG(JK),JPRB)
    DO JI=1,NLOENG(JK)
      IADR=JI+IADL(JK)
      ZS(IADR)=ZS(IADR)*ZW
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    3. GRID POINT - SPECTRAL TRANSFORM OF THE GRADIENT
!        -----------------------------------------------

IF (LELAM) THEN
  CALL ESPERAD(1,1,ZG1,ZS)
ELSE
  CALL REESPE(1,1,ZG1,ZS)
ENDIF

!cf: needless to write again how crazy the reordering looks like here - skipped again
!DO J=1,NSEFRE
!  ZPG(J)=ZG1(NSPINDX(J))
!ENDDO
ZPG(:)=ZG1(:)

!     ------------------------------------------------------------------

!*    4. ADDITION OF A SPECTRAL TERM TO THE FUNCTION AND THE GRADIENT
!        ------------------------------------------------------------

!cf: beware that zpg(:) is now ordered like in state vector space.
! I modified the Arpege code accordingly, since this code looks correct and
! I abort the Aladin code which is clearly stupid.
! Doing this, I keep xpde and  xenm unchanged but I need to modify the
! addresses for zpx and zpg.

IF (LNEWORO3) THEN
 IF (LELAM) THEN
  CALL ABOR1('SIMREL: LNEWORO3 code must be updated to cycle CY26')
  DO JN=0,NMSMAX
    DO JM=0,NCPL4M(JN)-1
      PF=PF+2*XPDE(NESM0(JN)+JM)*((ZPX(NESM0(JN)+JM)-XENM(NESM0(JN)+JM))**2)
      ZPG(NESM0(JN)+JM)=ZPG(NESM0(JN)+JM) &
      & +4*XPDE(NESM0(JN)+JM)*(ZPX(NESM0(JN)+JM)-XENM(NESM0(JN)+JM))
    ENDDO
  ENDDO
 ELSE
  J=0
  DO JN=0,NSMAX
    DO JM=-JN,JN
      J=J+1
      IF (JM==0) THEN
        PF=PF+XPDE(NASN0(JN))*((ZPX(NSPINDX(J))-XENM(NASN0(JN)))**2)
        ZPG(NSPINDX(J))=ZPG(NSPINDX(J)) &
        & +2*XPDE(NASN0(JN))*(ZPX(NSPINDX(J))-XENM(NASN0(JN)))
      ELSE
        PF=PF+2*XPDE(NASN0(JN)+JM)*((ZPX(NSPINDX(J))-XENM(NASN0(JN)+JM))**2)
        ZPG(NSPINDX(J))=ZPG(NSPINDX(J)) &
        & +4*XPDE(NASN0(JN)+JM)*(ZPX(NSPINDX(J))-XENM(NASN0(JN)+JM))
      ENDIF
    ENDDO
  ENDDO
 ENDIF 
ENDIF


PG=ZPG
PX=ZPX

RETURN
END SUBROUTINE SIMREL
