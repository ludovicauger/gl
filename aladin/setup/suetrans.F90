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
!        R. El Khatib  06-Feb-2013 LDEQ_REGIONS=.F. in LAM
!        A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules 
!                                and renamed namelists and functions
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV,LMPOFF 
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NSMAX   ,NMSMAX   ,NDGUXG
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : N_REGIONS_NS ,N_REGIONS_EW  ,N_REGIONS
USE YOMMP0   , ONLY : LSPLIT   ,NCOMBFLEN, LSYNC_TRANS
USE YOMTRANS , ONLY : NPROMATR ,NEPROMATR,RDISTR_E ,NMAX_RESOL, &
 & LMONO_TRANS, LUSEFLT, LUSERPNM, LKEEPRPNM
USE YOMCST   , ONLY : RA
USE YEMGEO   , ONLY : EXWN,EYWN 
USE YEMDYN   , ONLY : TCDIS
USE YEMDIM   , ONLY : NNOEXTZL, NNOEXTZG

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=5) ,OPTIONAL, INTENT(IN)    :: CDMODE
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KNBXRESOL
INTEGER(KIND=JPIM), OPTIONAL, INTENT(OUT) :: KMDLRESOL

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDGUX
INTEGER(KIND=JPIM) :: IRESOL
INTEGER(KIND=JPIM) :: I_REGIONS(NPROC+2)
LOGICAL            :: LLEQ_REGIONS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=5) :: CLMODE

!     ------------------------------------------------------------------

#include "namtrans.nam.h"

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

!*     1.  Default values for namelist variables

CLMODE='SETUP'
IF (PRESENT(CDMODE)) CLMODE=CDMODE

LMONO_TRANS=(CLMODE == 'MONO1')
NPROMATR = 0
NEPROMATR = 0
RDISTR_E=0._JPRB
NMAX_RESOL = 22
! LUSEFLT, LUSERPNM and LKEEPRPNM should not be used in LAM models,
!  they are set to .F. to avoid uninitialised values.
LUSEFLT = .FALSE.
LUSERPNM = .FALSE.
LKEEPRPNM = .FALSE.

!*     2.  Read namelist

CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)

!*     3.  Checkings

IF (PRESENT(KNBXRESOL)) NMAX_RESOL=NMAX_RESOL+KNBXRESOL

IDGUX=NDGUXG+INT((RDISTR_E*(NDGLG-NDGUXG)))

!*     4.  Printings

WRITE(NULOUT,*) 'Printings in SUETRANS:'
WRITE(NULOUT,'('' NMAX_RESOL = '', I3,'' NPROMATR = '',I4, '' NEPROMATR = '',I4)') &
 & NMAX_RESOL,NPROMATR,NEPROMATR
WRITE(NULOUT,'('' RDISTR_E = '', E16.6,'' IDGUX = '',I6)') RDISTR_E, IDGUX
IF (RDISTR_E < 0._JPRB .OR. RDISTR_E > 1._JPRB) THEN
  CALL ABOR1("SUETRANS : RDISTR_E SHOULD BE BETWEEN 0. AND 1.")
ENDIF
WRITE(NULOUT,*) ' LUSEFLT=',LUSEFLT
WRITE(NULOUT,*) ' LUSERPNM=',LUSERPNM,' LKEEPRPNM=',LKEEPRPNM

!*     5.  Setup

LLEQ_REGIONS=.FALSE.

IF (CLMODE == 'MONO1') THEN
  CALL ETRANS_END('INTER')
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KMAX_RESOL=NMAX_RESOL)
ELSEIF (CLMODE == 'RESET' ) THEN
  CALL ETRANS_END('INTER')
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,&
   & KMAX_RESOL=NMAX_RESOL,&
   & KPROMATR=NEPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
   & LDMPOFF=LMPOFF,LDEQ_REGIONS=LLEQ_REGIONS,&
   & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW,&
   & PRAD=RA)
  ! now that we know the actual size of N_REGIONS we can allocate it and copy
  ! over values from the temporary location
   IF (.NOT. ASSOCIATED(N_REGIONS)) ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
   N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)
ELSEIF (CLMODE == 'SETUP' ) THEN
  CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,&
   & KMAX_RESOL=NMAX_RESOL,&
   & KPROMATR=NEPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
   & LDMPOFF=LMPOFF,LDEQ_REGIONS=LLEQ_REGIONS,&
   & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW) 
  ! now when we know the actual size of N_REGIONS we can allocate it and copy
  ! over values from the temporary location
  IF (.NOT. ASSOCIATED(N_REGIONS)) ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
  N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)

  CALL ESETUP_TRANS(KMSMAX=NMSMAX,KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
   & LDSPLIT=LSPLIT,KTMAX=NSMAX,KDGUX=IDGUX,PEXWN=EXWN,KRESOL=IRESOL,&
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
