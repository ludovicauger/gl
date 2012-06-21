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
!        R. El Khatib 03-01-24 LMPOFF
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV ,LMPOFF
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NTMAX
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : LSPLIT   ,NAPSETS  ,LIMP    ,NCOMBFLEN, LIMP_NOOLAP
USE YOMOMPDIST , ONLY : LOMPDIST
USE YOEPHY   , ONLY : LERADI
USE YOMWAVELET , ONLY : LJBWAVELET, NMAX_RESOL
IMPLICIT NONE

INTEGER_M :: IRESOL,IPROMATR

#include "namtrans.h"

INTERFACE
#include "setup_trans0.h"
#include "setup_trans.h"
END INTERFACE

!      -----------------------------------------------------------------

IF (LJBWAVELET) THEN
  NMAX_RESOL = 20
ELSE
  NMAX_RESOL = 1
ENDIF

!GM Increase max number of grids if ecmwf radiation
!GM I would have prefered to have used LRADGRID but it has not been set yet
!GM Use of LERADI is therefore a compromise here
IF( LERADI ) NMAX_RESOL=NMAX_RESOL+1
IPROMATR = 0

CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)
WRITE(NULOUT,*)'SUTRANS:NMAX_RESOL=',NMAX_RESOL,' IPROMATR = ',IPROMATR

CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
 & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=NMAX_RESOL,&
 & KPROMATR=IPROMATR,KCOMBFLEN=NCOMBFLEN,LDALLOPERM=LOMPDIST,LDIMP=LIMP,&
 & LDIMP_NOOLAP=LIMP_NOOLAP,LDMPOFF=LMPOFF)

CALL SETUP_TRANS(KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
 & LDSPLIT=LSPLIT,KAPSETS=NAPSETS,KTMAX=NTMAX,KRESOL=IRESOL)

!  The main transforms do not specify KRESOL. I.e. they default to KRESOL=1.
IF (IRESOL/=1) THEN
  CALL ABOR1 ('SUTRANS: MODEL RESOLUTION MUST HAVE KRESOL==1')
ENDIF

!  Use of multiple resolutions is probably incompatible with LOMPDIST.
IF (LJBWAVELET .AND. LOMPDIST) THEN
  CALL ABOR1 ('SUTRANS: LJBWAVELET IS PROBABLY INCOMPATIBLE WITH LOMPDIST')
ENDIF

!      -----------------------------------------------------------------

END SUBROUTINE SUTRANS
