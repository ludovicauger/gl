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

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NSEFRE   ,NSPEC2   ,NSMAX    ,NMSMAX
USE PTRSPOR  , ONLY : XREV     ,XPDS     ,XENM     ,XPDE      
USE YOMCLA   , ONLY : HDIM     ,QPOWER   ,QCONST   ,LNEWORO  ,&
           &LNEWORO2 ,LNEWORO3 
USE YOMLEG   , ONLY : RW
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
USE YOMCT0   , ONLY : LELAM
USE YOMLAP   , ONLY : NSPINDX  ,NASN0
USE YEMLAP   , ONLY : NESM0    ,NCPL4M  ,NCPLN
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KINDIC
INTEGER_M :: KN
INTEGER_M, INTENT(IN) :: KITER

!     DUMMY REAL SCALARS
REAL_B :: PF

TYPE (DISTRIBUTED_VECTOR),INTENT(INOUT)  :: PX
TYPE (DISTRIBUTED_VECTOR),INTENT(OUT)    :: PG

REAL_B :: ZS(NBDYSZ)
REAL_B :: ZX1(NSPEC2),ZG1(NSPEC2)
REAL_B :: ZPX(NSEFRE),ZPG(NSEFRE)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JI, JK, JM, JN

!     LOCAL REAL SCALARS
REAL_B :: ZFDIF, ZCST


!     ------------------------------------------------------------------

!*    1. SPECTRAL - GRID POINT TRANSFORM OF THE ARGUMENT
!        -----------------------------------------------

ZPX(:)=PX
IF (LELAM) THEN
  DO J=1,NSEFRE
    ZX1(NSPINDX(J))=ZPX(J)
  ENDDO
  CALL ESPEREE(1,1,ZX1,ZS)
ELSE
  CALL SPREORD(1,ZPX,ZX1,.TRUE.)
  CALL SPEREE(1,1,ZX1,ZS)
ENDIF

!     ------------------------------------------------------------------

!*    2. CALCULATION OF THE FUNCTION AND ITS GRADIENT.
!        ---------------------------------------------

PF = _ZERO_
IF (LNEWORO) THEN
  DO JK=1,NDGL
    DO JI=1,NLOEN(JK)
      PF=PF+(ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))/HDIM)&
       &**XPDS(JI+NSTAGP(JK))&
       &* RW(JK)/REAL(NLOEN(JK),JPRB)
      ZS(JI+NSTAGP(JK))=XPDS(JI+NSTAGP(JK))*&
       &(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))*&
       &(ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))/HDIM)**&
       &(XPDS(JI+NSTAGP(JK))-_TWO_)&
       &/HDIM**2

    ENDDO
  ENDDO

ELSEIF (LNEWORO2) THEN
  ZCST=QCONST**QPOWER
  DO JK=1,NDGL
    DO JI=1,NLOEN(JK)
      ZFDIF=XPDS(JI+NSTAGP(JK))*&
       &(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**2 &
       &+ZCST*ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**QPOWER
      PF=PF+ZFDIF*RW(JK)/REAL(NLOEN(JK),JPRB)
      ZS(JI+NSTAGP(JK))=_TWO_*XPDS(JI+NSTAGP(JK))*&
       &(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))&
       &+ZCST*QPOWER*(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))&
       &* ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**(QPOWER-_TWO_)
    ENDDO
  ENDDO

ELSE
  DO JK=1,NDGL
    DO JI=1,NLOEN(JK)
      PF=PF+XPDS(JI+NSTAGP(JK))*&
       &(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**2*RW(JK)&
       &/REAL(NLOEN(JK),JPRB)
      ZS(JI+NSTAGP(JK))=_TWO_*XPDS(JI+NSTAGP(JK))*&
       &(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    3. GRID POINT - SPECTRAL TRANSFORM OF THE GRADIENT
!        -----------------------------------------------

IF (LELAM) THEN
  DO JK=1,NDGL
    DO JI=1,NLOEN(JK)
      ZS(JI+NSTAGP(JK))=ZS(JI+NSTAGP(JK))*RW(JK)/REAL(NLOEN(JK),JPRB)
    ENDDO
  ENDDO
  CALL ESPERAD(1,1,ZG1,ZS,.FALSE.)
ELSE
  CALL REESPE(1,1,ZG1,ZS)
ENDIF
DO J=1,NSEFRE
  ZPG(J)=ZG1(NSPINDX(J))
ENDDO

!     ------------------------------------------------------------------

!*    4. ADDITION OF A SPECTRAL TERM TO THE FUNCTION AND THE GRADIENT
!        ------------------------------------------------------------

IF (LNEWORO3) THEN
 IF (LELAM) THEN
  DO JN=0,NMSMAX
    DO JM=0,NCPL4M(JN)-1
      PF=PF+2*XPDE(NESM0(JN)+JM)*((ZPX(NESM0(JN)+JM)-XENM(NESM0(JN)+JM))**2)
      ZPG(NESM0(JN)+JM)=ZPG(NESM0(JN)+JM) &
      & +4*XPDE(NESM0(JN)+JM)*(ZPX(NESM0(JN)+JM)-XENM(NESM0(JN)+JM))
    ENDDO
  ENDDO
 ELSE
  DO JN=0,NSMAX
    DO JM=-JN,JN
      IF (JM==0) THEN
        PF=PF+XPDE(NASN0(JN))*((ZPX(NASN0(JN))-XENM(NASN0(JN)))**2)
        ZPG(NASN0(JN))=ZPG(NASN0(JN)) &
        & +2*XPDE(NASN0(JN))*(ZPX(NASN0(JN))-XENM(NASN0(JN)))
      ELSE
        PF=PF+2*XPDE(NASN0(JN)+JM)*((ZPX(NASN0(JN)+JM)-XENM(NASN0(JN)+JM))**2)
        ZPG(NASN0(JN)+JM)=ZPG(NASN0(JN)+JM) &
        & +4*XPDE(NASN0(JN)+JM)*(ZPX(NASN0(JN)+JM)-XENM(NASN0(JN)+JM))
      ENDIF
    ENDDO
  ENDDO
 ENDIF 
ENDIF


PG%LOCAL(:)=ZPG(PG%LOCAL_START:PG%LOCAL_END)
PX%LOCAL(:)=ZPX(PX%LOCAL_START:PX%LOCAL_END)

RETURN
END SUBROUTINE SIMREL
