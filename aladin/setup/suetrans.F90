SUBROUTINE SUETRANS(YDGEOMETRY)

!**** *SUETRANS * - Resolution dependent Initialization of the transform package (LAM models)

!     Purpose.  Resolution dependent Initialization of the transform package (LAM models)
!     --------

!**   Interface.  CALL SUETRANS
!     ---------- 

!     Explicit arguments :
!     --------------------

!     Externals.
!     ----------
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
!        R. El Khatib  07-Apr-2005 NPROMATR saved in YOMTRANS
!        06-10-16 A. Bogatchev: Phasing CY  32, LEQ_REGIONS partitioning
!        07-08-31  Y.Seity : Add LSYNC_TRANS
!        A. Bogatchev  21-Sep_2010 phasing cy37
!        T. Montmerle (May 2011) : oopsimization
!        D. Degrauwe Feb 2012 : alternative extension zone (E')
!        R. El Khatib  02-Mar-2012 Support for mixed multi-resolutions
!                      + missed monkey business
!        R. El Khatib  24-Jul-2012 Improved support for mixed multi-resolution
!        R. El Khatib  06-Feb-2013 LDEQ_REGIONS=.F. in LAM
!        A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules 
!                                and renamed namelists and functions
!                                O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULNAM
USE YOMMP0   , ONLY : LSPLIT
USE YEMGEO   , ONLY : YREGEO
USE YEMDYN   , ONLY : YREDYN
USE YEMDIM   , ONLY : YREDIM
USE YOMTRANS , ONLY : RDISTR_E, LUSEFLT, LUSERPNM, LKEEPRPNM, LFFT992, &
                    & LFFTW, LALLOPERM

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IDGUX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namtrans.nam.h"

#include "esetup_trans.h"

#include "abor1.intfb.h"

#include "posnam.intfb.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUETRANS',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & TCDIS=>YREDYN%TCDIS, &
 & NNOEXTZL=>YREDIM%NNOEXTZL, NNOEXTZG=>YREDIM%NNOEXTZG, &
 & NLOENG=>YDGEOMETRY%YRGEM%NLOENG, &
 & NRESOL=>YDGEOMETRY%YRDIM%NRESOL, NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, &
 & NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, &
 & EXWN=>YREGEO%EXWN, EYWN=>YREGEO%EYWN)
!     ------------------------------------------------------------------

LFFT992 = .TRUE.
LFFTW = .FALSE.

CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)

WRITE(NULOUT,*) ' LFFT992=',LFFT992,' LFFTW=',LFFTW
IF (LFFTW .AND. LFFT992) THEN
  WRITE(NULOUT,*) ' WARNING : LFFT992 WILL PREVAIL'
ENDIF

!*     1.  Setup

IDGUX=NDGUXG+INT((RDISTR_E*(NDGLG-NDGUXG)))
CALL ESETUP_TRANS(KMSMAX=NMSMAX,KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
 & LDSPLIT=LSPLIT,KTMAX=NSMAX,KDGUX=IDGUX,PEXWN=EXWN,KRESOL=NRESOL,&
 & PEYWN=EYWN,PTCDIS=TCDIS,KNOEXTZL=NNOEXTZL,KNOEXTZG=NNOEXTZG,&
 & LDUSEFFT992=LFFT992,LDUSEFFTW=LFFTW)

IF (NRESOL/=1) THEN
  CALL ABOR1 ('SUETRANS: MODEL RESOLUTION MUST HAVE NRESOL==1')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUETRANS',1,ZHOOK_HANDLE)
END SUBROUTINE SUETRANS
