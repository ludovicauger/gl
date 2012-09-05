SUBROUTINE SUETRANS(CDMODE,KNBXRESOL,KMDLRESOL)

!**** *SUETRANS * - Initialize the transform package

!     Purpose.  Initialize the aladin transform package
!     --------

!**   Interface.  CALL SUETRANS
!     ---------- 

!     Explicit arguments :
!     --------------------
!        KNBXRESOL : number of spectral transforms resolutions needed by external softwares
!        KMDLRESOL : resolution indicator of the model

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib  07-Apr-2005 NPROMATR saved in YOMTRANS
!        06-10-16 A. Bogatchev: Phasing CY  32, LEQ_REGIONS partitioning
!        07-08-31  Y.Seity : Add LSYNC_TRANS
!        A. Bogatchev  21-Sep_2010 phasing cy37
!        T. Montmerle (May 2011) : oopsimization
!        D. Degrauwe Feb 2012 : alternative extension zone (E')
!        R. El Khatib  02-Mar-2012 Support for mixed multi-resolutions
!                      + missed monkey business
!        R. El Khatib  24-Jul-2012 Improved support for mixed multi-resolution
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV,LMPOFF, &
 & N_REGIONS_NS ,N_REGIONS_EW  ,N_REGIONS
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NTMAX   ,NMSMAX   ,NDGUXG
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : LSPLIT   ,NCOMBFLEN, LEQ_REGIONS, LSYNC_TRANS
USE YOMTRANS , ONLY : NPROMATR ,NEPROMATR,RDISTR_E ,NMAX_RESOL, LMONO_TRANS, &
 & NMAX_RESOL, LUSEFLT, LUSERPNM, LKEEPRPNM
USE YOEPHY   , ONLY : LERADI
USE YEMGEO   , ONLY : EXWN,EYWN 
USE YEMDYN   , ONLY : TCDIS
USE YOMJG    , ONLY : JB_STRUCT ! WJBCONF%NMAX_RESOL
USE YOMCOAPHY , ONLY : NPHYINT
USE YOMCST, ONLY     : RA
USE YEMDIM, ONLY : NNOEXTZL, NNOEXTZG

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=5) ,OPTIONAL, INTENT(IN)    :: CDMODE
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KNBXRESOL
INTEGER(KIND=JPIM), OPTIONAL, INTENT(OUT) :: KMDLRESOL

INTEGER(KIND=JPIM) :: IRESOL
INTEGER(KIND=JPIM) :: IDGUX
INTEGER(KIND=JPIM) :: I_REGIONS(NPROC+2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=5) :: CLMODE
!     ------------------------------------------------------------------

#include "namtrans.h"

INTERFACE
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "etrans_end.h"
END INTERFACE

#include "posnam.intfb.h"
#include "abor1.intfb.h"

!      -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUETRANS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
CLMODE='SETUP'
IF (PRESENT(CDMODE)) CLMODE=CDMODE
IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
  JB_STRUCT%WJBCONF%NMAX_RESOL = 20
ELSE
  JB_STRUCT%WJBCONF%NMAX_RESOL = 1
ENDIF
LMONO_TRANS=(CLMODE == 'MONO1')

!GM Increase max number of grids if ecmwf radiation
!GM I would have prefered to have used LRADGRID but it has not been set yet
!GM Use of LERADI is therefore a compromise here
IF( LERADI ) JB_STRUCT%WJBCONF%NMAX_RESOL=JB_STRUCT%WJBCONF%NMAX_RESOL+1
IF( NPHYINT > 0) JB_STRUCT%WJBCONF%NMAX_RESOL=JB_STRUCT%WJBCONF%NMAX_RESOL+1
NPROMATR = 0
NEPROMATR = 0
RDISTR_E=0._JPRB
CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)

NMAX_RESOL=JB_STRUCT%WJBCONF%NMAX_RESOL
IF (PRESENT(KNBXRESOL)) NMAX_RESOL=NMAX_RESOL+KNBXRESOL

IDGUX=NDGUXG+INT((RDISTR_E*(NDGLG-NDGUXG)))

WRITE(NULOUT,*)'SUETRANS:JB_STRUCT%WJBCONF%NMAX_RESOL=',JB_STRUCT%WJBCONF%NMAX_RESOL
WRITE(NULOUT,'('' NMAX_RESOL = '', I3,'' NPROMATR = '',I4, '' NEPROMATR = '',I4)') &
 & NMAX_RESOL,NPROMATR,NEPROMATR
WRITE(NULOUT,'('' RDISTR_E = '', E16.6,'' IDGUX = '',I6)') RDISTR_E, IDGUX
IF (RDISTR_E < 0._JPRB .OR. RDISTR_E > 1._JPRB) THEN
  CALL ABOR1("SUETRANS : RDISTR_E SHOULD BE BETWEEN 0. AND 1.")
ENDIF
IF (CLMODE == 'MONO1') THEN
  CALL ETRANS_END('INTER')
  call SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KMAX_RESOL=NMAX_RESOL) 
ELSEIF (CLMODE == 'RESET' ) THEN
  CALL ETRANS_END('INTER')
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=JB_STRUCT%WJBCONF%NMAX_RESOL,&
   & KPROMATR=NEPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
   & LDMPOFF=LMPOFF,LDEQ_REGIONS=LEQ_REGIONS,&
   & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW,&
   & PRAD=RA)
! now that we know the actual size of N_REGIONS we can allocate it and copy
! over values from the temporary location
   IF (.NOT. ALLOCATED(N_REGIONS)) ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
   N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)
ELSEIF (CLMODE == 'SETUP' ) THEN
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=NMAX_RESOL,&
   & KPROMATR=NEPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
   & LDMPOFF=LMPOFF,LDEQ_REGIONS=LEQ_REGIONS,&
   & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW) 

  ! now when we know the actual size of N_REGIONS we can allocate it and copy
  ! over values from the temporary location
  ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
  N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)
  CALL ESETUP_TRANS(KMSMAX=NMSMAX,KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
   & LDSPLIT=LSPLIT,KTMAX=NTMAX,KDGUX=IDGUX,PEXWN=EXWN,KRESOL=IRESOL,&
   & PEYWN=EYWN,PTCDIS=TCDIS,KNOEXTZL=NNOEXTZL,KNOEXTZG=NNOEXTZG)    
   IF (IRESOL/=1) THEN
     CALL ABOR1 ('SUETRANS: MODEL RESOLUTION MUST HAVE KRESOL==1')
   ENDIF
   IF (PRESENT(KMDLRESOL)) KMDLRESOL=IRESOL
ELSE
   CALL ABOR1('WRONG SUETRANS MODE')
ENDIF
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUETRANS',1,ZHOOK_HANDLE)
END SUBROUTINE SUETRANS
