SUBROUTINE SUETRANS(CDMODE)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib  07-Apr-2005 NPROMATR saved in YOMTRANS
!        06-10-16 A. Bogatchev: Phasing CY  32, LEQ_REGIONS partitioning
!        07-08-31  Y.Seity : Add LSYNC_TRANS
!        A. Bogatchev  21-Sep_2010 phasing cy37
!        T. Montmerle (May 2011) : oopsimization
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULNAM
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV,LMPOFF, &
 & N_REGIONS_NS ,N_REGIONS_EW  ,N_REGIONS
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NTMAX   ,NMSMAX   ,NDGUXG ,&
  & NDLUXG  ,NDLON  ,NDLUNG  ,NDGUNG  ,LNOEXTZ
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : LSPLIT   ,NCOMBFLEN, LEQ_REGIONS, LSYNC_TRANS
USE YOMTRANS , ONLY : NPROMATR ,NEPROMATR, RDISTR_E,    LMONO_TRANS
USE YOEPHY   , ONLY : LERADI
USE YEMGEO   , ONLY : EXWN,EYWN 
USE YEMDYN   , ONLY : TCDIS
USE YOMJG    , ONLY : JB_STRUCT ! WJBCONF%NMAX_RESOL
USE YOMCST, ONLY     : RA

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=5) ,OPTIONAL, INTENT(IN)    :: CDMODE

INTEGER(KIND=JPIM) :: IMAX_RESOL
INTEGER(KIND=JPIM) :: IDGUX
INTEGER(KIND=JPIM),ALLOCATABLE :: IDLON(:)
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
IMAX_RESOL = 1
LMONO_TRANS=(CLMODE == 'MONO1')

!GM Increase max number of grids if ecmwf radiation
!GM I would have prefered to have used LRADGRID but it has not been set yet
!GM Use of LERADI is therefore a compromise here
IF( LERADI ) JB_STRUCT%WJBCONF%NMAX_RESOL=JB_STRUCT%WJBCONF%NMAX_RESOL+1
NEPROMATR = 0
RDISTR_E=0._JPRB
CALL POSNAM(NULNAM,'NAMTRANS')
READ(NULNAM,NAMTRANS)
IF (RDISTR_E < 0._JPRB .OR. RDISTR_E > 1._JPRB) THEN
  CALL ABOR1("SUETRANS : RDISTR_E SHOULD BE BETWEEN 0. AND 1.")
ENDIF
WRITE(NULOUT,*)'SUETRANS:IMAX_RESOL=',IMAX_RESOL,' NEPROMATR = ',NEPROMATR
WRITE(NULOUT,*)'SUETRANS:RDISTR_E=',RDISTR_E
IF (CLMODE == 'MONO1') THEN
  CALL ETRANS_END('INTER')
  call SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KMAX_RESOL=IMAX_RESOL) 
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
   & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=IMAX_RESOL,&
   & KPROMATR=NEPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
   & LDMPOFF=LMPOFF,LDEQ_REGIONS=LEQ_REGIONS,&
   & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW)
ENDIF

  ! now when we know the actual size of N_REGIONS we can allocate it and copy
  ! over values from the temporary location
  ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
  N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)
  CALL ESETUP_TRANS(KMSMAX=NMSMAX,KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
   & LDSPLIT=LSPLIT,KTMAX=NTMAX,KDGUX=IDGUX,PEXWN=EXWN,&
   & PEYWN=EYWN,PTCDIS=TCDIS)    
ELSE
  IDGUX=NDGUXG+INT((RDISTR_E*(NDGLG-NDGUXG)))
  ALLOCATE(IDLON(NDGLG))
  IDLON(:)=NLOENG(:)
ENDIF
CALL ESETUP_TRANS(KMSMAX=NMSMAX,KSMAX=NSMAX,KDGL=NDGLG,KDGUX=IDGUX,&
 & KLOEN=IDLON,LDSPLIT=LSPLIT,KTMAX=NTMAX,PEXWN=EXWN,&
 & PEYWN=EYWN,PTCDIS=TCDIS)    
DEALLOCATE(IDLON)
IF (LHOOK) CALL DR_HOOK('SUETRANS',1,ZHOOK_HANDLE)
END SUBROUTINE SUETRANS
