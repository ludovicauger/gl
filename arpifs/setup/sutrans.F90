SUBROUTINE SUTRANS

!**** *SUTRANS * - Initialize the transform package

!     Purpose.  Initialize the transform package
!     --------

!**   Interface.  CALL SUTRANS
!     ---------- 

!     Explicit arguments :  None
!     --------------------
!        Called by SU0YOMB.


!     Externals.
!     ----------
!        SETUP_TRANS0 - basic initialization
!        SETUP_TRANS  - resolution dependent initialization

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25

!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV,LELAM
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NTMAX
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : LSPLIT   ,NAPSETS  ,LIMP    ,NCOMBFLEN
USE YOMOMPDIST , ONLY : LOMPDIST

IMPLICIT NONE

INTEGER_M :: IMAX_RESOL,IPROMATR

#include "namtrans.h"

INTERFACE
#include "setup_trans0.h"
#include "setup_trans.h"
END INTERFACE

!      -----------------------------------------------------------------

IMAX_RESOL = 1
IPROMATR = 0

CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)
WRITE(NULOUT,*)'SUTRANS:IMAX_RESOL=',IMAX_RESOL,' IPROMATR = ',IPROMATR

IF(.NOT.LELAM) THEN
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=IMAX_RESOL,&
   & KPROMATR=IPROMATR,KCOMBFLEN=NCOMBFLEN,LDALLOPERM=LOMPDIST,LDIMP=LIMP)

  CALL SETUP_TRANS(KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
   & LDSPLIT=LSPLIT,KAPSETS=NAPSETS,KTMAX=NTMAX)
ELSE
  CALL ABOR1('SUTRANS : New transform package does not yet support LELAM')
ENDIF

!      -----------------------------------------------------------------

END SUBROUTINE SUTRANS
