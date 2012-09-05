SUBROUTINE SUTRANS(CDMODE,KNBXRESOL,KMDLRESOL)

!**** *SUTRANS * - Initialize the transform package

!     Purpose.  Initialize the transform package
!     --------

!**   Interface.  CALL SUTRANS
!     ---------- 

!     Explicit arguments :
!     --------------------
!        CDMODE    :
!        KNBXRESOL : number of spectral transforms resolutions needed by external softwares
!        KMDLRESOL : resolution indicator of the model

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
!        G.Mozdzynski  13-Sep-2006 LEQ_REGION partitioning
!        Y.Seity       31-Aug-2007 LSYNC_TRANS, and RDISTR_E
!        G. Radnoti    16-03-2009  Option to switch to/from mono tasking transforms 
!        M.Hamrud/N.Wedi 16-Nov-2011 Fast Legendre Transform
!        R. El Khatib  02-Mar-2012 Support for mixed multi-resolutions
!        R. El Khatib  24-Jul-2012 Improved support for mixed multi-resolution
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV ,LMPOFF    ,&
 & N_REGIONS_NS ,N_REGIONS_EW  ,N_REGIONS
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NTMAX
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : LSPLIT   ,NCOMBFLEN  ,LEQ_REGIONS, LSYNC_TRANS
USE YOMTRANS , ONLY : NPROMATR ,NEPROMATR,RDISTR_E ,NMAX_RESOL, &
 & LMONO_TRANS,LUSEFLT ,LUSERPNM, LKEEPRPNM
USE YOMCST   , ONLY : RA

!      -----------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=5) ,OPTIONAL, INTENT(IN)    :: CDMODE
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KNBXRESOL
INTEGER(KIND=JPIM), OPTIONAL, INTENT(OUT) :: KMDLRESOL

!      -----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IRESOL
INTEGER(KIND=JPIM) :: I_REGIONS(NPROC+2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=5) :: CLMODE

!      -----------------------------------------------------------------

#include "namtrans.h"

INTERFACE
#include "setup_trans0.h"
#include "setup_trans.h"
#include "trans_end.h"
END INTERFACE

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!      -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUTRANS',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------------

!*     1.  Default values for namelist variables

CLMODE='SETUP'
IF (PRESENT(CDMODE)) CLMODE=CDMODE

LMONO_TRANS=(CLMODE == 'MONO1')
NPROMATR = 0
NEPROMATR = 0
RDISTR_E=0._JPRB
NMAX_RESOL = 22 
LUSEFLT = NSMAX > 1280
LUSERPNM = .NOT.LUSEFLT
LKEEPRPNM = .NOT.LUSEFLT

!*     2.  Read namelist

CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)

!*     3.  Checkings

IF (PRESENT(KNBXRESOL)) NMAX_RESOL=NMAX_RESOL+KNBXRESOL

!*     4.  Printings

WRITE(NULOUT,*) 'Printings in SUTRANS:'
WRITE(NULOUT,'('' NMAX_RESOL = '', I3,'' NPROMATR = '',I4, '' NEPROMATR = '',I4)') &
 & NMAX_RESOL,NPROMATR,NEPROMATR
WRITE(NULOUT,*) ' RDISTR_E=',RDISTR_E
WRITE(NULOUT,*) ' LUSEFLT=',LUSEFLT
WRITE(NULOUT,*) ' LUSERPNM=',LUSERPNM,' LKEEPRPNM=',LKEEPRPNM

!*     5.  Setup

IF (CLMODE == 'MONO1') THEN
  CALL TRANS_END('INTER')
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KMAX_RESOL=NMAX_RESOL) 
ELSEIF (CLMODE == 'RESET' ) THEN
  CALL TRANS_END('INTER')
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV, &
   & KMAX_RESOL=NMAX_RESOL,&
   & KPROMATR=NPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
   & LDMPOFF=LMPOFF,LDEQ_REGIONS=LEQ_REGIONS,&
   & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW,&
   & PRAD=RA)
   ! now that we know the actual size of N_REGIONS we can allocate it and copy
   ! over values from the temporary location
   IF (.NOT. ALLOCATED(N_REGIONS)) ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
   N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)
ELSEIF (CLMODE == 'SETUP' ) THEN
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV, &
   & KMAX_RESOL=NMAX_RESOL,&
   & KPROMATR=NPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
   & LDMPOFF=LMPOFF,LDEQ_REGIONS=LEQ_REGIONS,&
   & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW,&
   & PRAD=RA)
   ! now that we know the actual size of N_REGIONS we can allocate it and copy
   ! over values from the temporary location
  ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
  N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)

  CALL SETUP_TRANS(KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
   & LDSPLIT=LSPLIT,&
   & KTMAX=NTMAX,KRESOL=IRESOL,LDUSEFLT=LUSEFLT,LDUSERPNM=LUSERPNM,&
   & LDKEEPRPNM=LKEEPRPNM)

   ! The main transforms do not specify KRESOL. I.e. they default to KRESOL=1.
   IF (IRESOL/=1) THEN
     CALL ABOR1 ('SUTRANS: MODEL RESOLUTION MUST HAVE KRESOL==1')
   ENDIF
   IF (PRESENT(KMDLRESOL)) KMDLRESOL=IRESOL
ELSE
   CALL ABOR1('WRONG SUTRANS MODE')
ENDIF

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUTRANS',1,ZHOOK_HANDLE)
END SUBROUTINE SUTRANS
