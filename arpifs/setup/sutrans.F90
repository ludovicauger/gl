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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib  07-Apr-2005 NPROMATR saved in YOMTRANS
!        D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV ,LMPOFF
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NTMAX
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : LSPLIT   ,NAPSETS  ,LIMP    ,NCOMBFLEN, LIMP_NOOLAP
USE YOMTRANS , ONLY : NPROMATR ,NEPROMATR
USE YOEPHY   , ONLY : LERADI
USE YOMWAVELET , ONLY : LJBWAVELET, NMAX_RESOL
USE YOMCOAPHY , ONLY : NPHYINT
IMPLICIT NONE

INTEGER(KIND=JPIM) :: IRESOL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "namtrans.h"

INTERFACE
#include "setup_trans0.h"
#include "setup_trans.h"
END INTERFACE

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUTRANS',0,ZHOOK_HANDLE)
IF (LJBWAVELET) THEN
  NMAX_RESOL = 20
ELSE
  NMAX_RESOL = 1
ENDIF

!GM Increase max number of grids if ecmwf radiation
!GM I would have prefered to have used LRADGRID but it has not been set yet
!GM Use of LERADI is therefore a compromise here
IF( LERADI ) NMAX_RESOL=NMAX_RESOL+1
IF( NPHYINT > 0) NMAX_RESOL=NMAX_RESOL+1
NPROMATR = 0

CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)
WRITE(NULOUT,*)'SUTRANS:NMAX_RESOL=',NMAX_RESOL,' NPROMATR = ',NPROMATR

CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
 & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=NMAX_RESOL,&
 & KPROMATR=NPROMATR,KCOMBFLEN=NCOMBFLEN,LDIMP=LIMP,&
 & LDIMP_NOOLAP=LIMP_NOOLAP,LDMPOFF=LMPOFF)  

CALL SETUP_TRANS(KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
 & LDSPLIT=LSPLIT,KAPSETS=NAPSETS,KTMAX=NTMAX,KRESOL=IRESOL)  

!  The main transforms do not specify KRESOL. I.e. they default to KRESOL=1.
IF (IRESOL/=1) THEN
  CALL ABOR1 ('SUTRANS: MODEL RESOLUTION MUST HAVE KRESOL==1')
ENDIF
IF (LHOOK) CALL DR_HOOK('SUTRANS',1,ZHOOK_HANDLE)

!      -----------------------------------------------------------------

END SUBROUTINE SUTRANS
