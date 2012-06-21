SUBROUTINE SUETRANS

!**** *SUETRANS * - Initialize the transform package

!     Purpose.  Initialize the aladin transform package
!     --------

!**   Interface.  CALL SUETRANS
!     ---------- 

!     Explicit arguments :  None
!     --------------------
!        Called by SU0YOMB.


!     Externals.
!     ----------
!        SETUP_TRANS0 - basic initialization
!        ESETUP_TRANS  - resolution dependent initialization

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!       G. Radnoti (exact analogy of SUTRANS) 

!     Modifications.
!     --------------
!        Original : 01-04-18
!        02-04-11 A. Bogatchev: Passing of TCDIS to transform package
!        03-04-25 A. Bogatchev: Introducing LMPOFF and LERADI after CY26
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV,LMPOFF
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NTMAX   ,NMSMAX   ,NDGUXG
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : LSPLIT   ,NAPSETS  ,LIMP    ,NCOMBFLEN
USE YOMOMPDIST , ONLY : LOMPDIST
USE YOEPHY   , ONLY   : LERADI
USE YEMGEO   , ONLY   : EXWN,EYWN 
USE YEMDYN   , ONLY   : TCDIS
USE TPM_GEN  , ONLY   : NMAX_RESOL
IMPLICIT NONE

INTEGER_M :: IMAX_RESOL,IPROMATR

#include "namtrans.h"

INTERFACE
#include "setup_trans0.h"
#include "esetup_trans.h"
END INTERFACE

!      -----------------------------------------------------------------

IMAX_RESOL = 1

!GM Increase max number of grids if ecmwf radiation
!GM I would have prefered to have used LRADGRID but it has not been set yet
!GM Use of LERADI is therefore a compromise here
IF( LERADI ) NMAX_RESOL=NMAX_RESOL+1
IPROMATR = 0

CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)
WRITE(NULOUT,*)'SUETRANS:IMAX_RESOL=',IMAX_RESOL,' IPROMATR = ',IPROMATR

CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=IMAX_RESOL,&
   & KPROMATR=IPROMATR,KCOMBFLEN=NCOMBFLEN,LDALLOPERM=LOMPDIST,LDIMP=LIMP,&
   & LDMPOFF=LMPOFF)
CALL ESETUP_TRANS(KMSMAX=NMSMAX,KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
   & LDSPLIT=LSPLIT,KAPSETS=NAPSETS,KTMAX=NTMAX,KDGUX=NDGUXG,PEXWN=EXWN,PEYWN=EYWN,PTCDIS=TCDIS)  

!      -----------------------------------------------------------------

END SUBROUTINE SUETRANS
