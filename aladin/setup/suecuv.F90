SUBROUTINE SUECUV

!**** *SUECUV * - initialize the curvature terms for the CPG

!     Purpose.
!     --------
!           Initialize COMMON YEMCUV

!**   Interface.
!     ----------
!        *CALL* *SUECUV*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!              COMMON YEMCUV

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-07-03
!        Modified : 95-06-01  F90
!        Modified : 96-01-25  P. Le Moigne (useless initialization of
!                             RIPI* terms)
!        Modified : 97-06-20  P. Le Moigne cleaning + lmessp
!        Modified : 97-07-10  P. Le Moigne compute gaussian weights
!        Modified : 98-02-26  D. Giard (E923)
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!        Modified : 99-11-28 G. Radnoti (cleaning), no need of DM-global treatment 
!        Modified : 00-02-02 D. Giard (cleaning for e923)
!                   01-03-11 G. Radnoti new transpack, remove lmessp
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    A. Bogatchev : 03-04-14 Initializing IVSETSC and introducing it in calling
!                            sequence of  EDIR_TRANS, EINV_TRANS after G.R.
!        O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LOUTPUT  ,NCONF    ,NPRTRV
USE YOMDIM   , ONLY : NDGLG    ,NDGENL   ,NSPEC2
USE YOMLEG   , ONLY : RW       ,RSQM2
USE YOMGEM   , ONLY : RATATH   ,RATATX   ,NLOENG   ,NGPTOT
USE YEMGEO   , ONLY : LMAP
USE YOMGC    , ONLY : GM       ,GAW
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,NPTRFLOFF   ,MYSETV


IMPLICIT NONE
INTERFACE
#include "edir_trans.h"
#include "einv_trans.h"
END INTERFACE


REAL_B, ALLOCATABLE :: ZGP(:,:,:), ZSPM(:,:)

INTEGER_M :: IENDLON, IGLG, IROF, ISTLON, JGL, JLON, JI
INTEGER_M :: IVSETSC(1),ILF


!     ------------------------------------------------------------------

!*       1.    Compute RATATH, RATATX
!              ----------------------

IF (NCONF /= 923) THEN ! Is it really needed ?? REK
  IF (LMAP) THEN
!   Compute spectral map factor
    ALLOCATE(ZGP(NGPTOT,1,1))
    DO JI=1,NGPTOT
      ZGP(JI,1,1)=GM(JI)
    ENDDO 
    IVSETSC(1)=NPRTRV
    IF (MYSETV == NPRTRV) THEN
      ILF=1
    ELSE
      ILF=0
    ENDIF 
    ALLOCATE(ZSPM(ILF,NSPEC2))
    CALL EDIR_TRANS(PSPSCALAR=ZSPM,PGP=ZGP,KPROMA=NGPTOT,KVSETSC=IVSETSC)
    DEALLOCATE(ZGP)
!   Compute derivatives of map factor
    ALLOCATE(ZGP(NGPTOT,3,1))
    CALL EINV_TRANS(PSPSCALAR=ZSPM,PGP=ZGP,KPROMA=NGPTOT,KVSETSC=IVSETSC,LDSCDERS=.TRUE.)
    DO JI=1,NGPTOT
      RATATH(JI)= _TWO_*ZGP(JI,2,1)
      RATATX(JI)=-_TWO_*ZGP(JI,3,1)
    ENDDO
    DEALLOCATE(ZGP)
    DEALLOCATE(ZSPM)
  ELSE
    RATATH(:)=_ZERO_
    RATATX(:)=_ZERO_
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    Compute RW, GAW, RSQM2
!              ----------------------

DO JGL=1,NDGLG
  RW(JGL)=_ONE_/REAL(NDGLG,JPRB)
ENDDO

IROF=1
DO JGL=1,NDGENL
  IGLG=MYLATS(JGL)
  ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
  IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
  DO JLON=ISTLON,IENDLON
    GAW(IROF)=RW(IGLG)/REAL(NLOENG(IGLG),JPRB)
    RSQM2 (IROF)=_ONE_
    IROF=IROF+1
  ENDDO
ENDDO

IF (LOUTPUT) THEN
  WRITE(NULOUT,*)' HOMOGENEOUS SETTING OF YOMLEG IN ALADIN '
  WRITE(UNIT=NULOUT,FMT='('' RW ='',F9.3)') RW(1)
  WRITE(UNIT=NULOUT,FMT='('' GAW ='',F9.3)') GAW(1)
  WRITE(UNIT=NULOUT,FMT='('' RSQM2 ='',F9.3)') RSQM2(1)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUECUV
