SUBROUTINE SUTRANS()

!**** *SUTRANS * - Resolution dependent Initialization of the transform package

!     Purpose.  Resolution dependent Initialization of the transform package
!     --------

!**   Interface.  CALL SUTRANS
!     ---------- 

!     Explicit arguments :
!     --------------------

!     Externals.
!     ----------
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
!        G.Mozdzynski  13-Sep-2006 LEQ_REGION partitioning
!        G. Radnoti    16-03-2009  Option to switch to/from mono tasking transforms 
!        M.Hamrud/N.Wedi 16-Nov-2011 Fast Legendre Transform
!        R. El Khatib  02-Mar-2012 Support for mixed multi-resolutions
!        R. El Khatib  24-Jul-2012 Improved support for mixed multi-resolution
!        T.Wilhelmsson 16-Aug-2013 Move resolution independent setup to SUTRANS0
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMMP0   , ONLY : LSPLIT
USE YOMTRANS , ONLY : LUSEFLT, LUSERPNM, LKEEPRPNM

!      -----------------------------------------------------------------

IMPLICIT NONE

!      -----------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------------

#include "setup_trans.h"

#include "abor1.intfb.h"

!      -----------------------------------------------------------------
ASSOCIATE(NLOENG=>YRGEM%NLOENG, &
 & NRESOL=>YRDIM%NRESOL, NDGLG=>YRDIM%NDGLG, NSMAX=>YRDIM%NSMAX)
IF (LHOOK) CALL DR_HOOK('SUTRANS',0,ZHOOK_HANDLE)

!*     1.  Setup

CALL SETUP_TRANS(KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
 & LDSPLIT=LSPLIT,&
 & KRESOL=NRESOL,LDUSEFLT=LUSEFLT,LDUSERPNM=LUSERPNM,&
 & LDKEEPRPNM=LKEEPRPNM)

! The main transforms do not specify KRESOL. I.e. they default to KRESOL=1.
IF (NRESOL/=1) THEN
  CALL ABOR1 ('SUTRANS: MODEL RESOLUTION MUST HAVE KRESOL==1')
ENDIF

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUTRANS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUTRANS
