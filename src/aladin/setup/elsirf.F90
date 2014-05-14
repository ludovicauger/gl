SUBROUTINE ELSIRF(KFIC,LDFIRST)

!**** *ELSIRF* - Read data.
!     Purpose : Read initial and lateral boundary data from compacted files.
!     -------

!** Interface :
!   ----------
!              *CALL* *ELSIRF(KFIC,LDFIRST)*
!   Explicit arguments :
!   -------------------
!              KFIC    : the number of file for lateral boundary data
!              LDFIRST : logical equal to .TRUE. if initial data must be read.

!   Implicit arguments :
!   -------------------
!             none
!   Method.
!   ------

!   Externals.
!   ---------
!              SUSPEC - for initialize the spectral fields

!   Reference.
!   ---------
!     Documentation of ARPEGE/ALADIN

!   Author.
!   ------
!    V. Ivanovici
!    Original : 92-06-30

!   Modifications.
!   -------------
!    Modified : P. Smolikova 02-09-30 (interface to SUSPEC for d4 in NH)
!    R. El Khatib : 02-02-19 SPECFITA rewritten
!    Modified : G. Hello 03-09-19 call to gnhpdvdconv with LNHDYN
!    Modified : G. Radnoti 03-10-02 LGPUA replaced by YGFL%NUMGPFLDS>0 
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    A.Bogatchev   21-Feb-2006 Changed call to SUSPEC
!    A.Bogatchev   20-Oct-2006 replaced NGP wtih  NSURFL
!    Modified : A. Alias  07-03 Mass correction in ALADIN
!    R. ElKhatib   24-Oct-2008 Merge YEMOP and YOMOP, cleanings, LBCINC
!    K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!    M. Hortal (April 2013): Boundary conditions applied in spectral space
!         in the case of no extension zone in grid-point space
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOP    , ONLY : CETSTAMP, LBCINC
USE YOMSP    , ONLY : SPOR ,SPA3 ,SPA2, SPA1, SPVOR, SPDIV, SPT, &
 &SPSPD, SPSVD, SPSP
USE YOMSPBD  , ONLY : LSPBDC, SPVORBD, SPDIVBD, SPTBD, SPSPBD, &
 &SPSPDBD, SPSVDBD, SPNHXBD, SPGFLBD, SPA3BD, SPA2BD, SPA3CPL, &
 &SPA2CPL, SPUBBD, SPVBBD, SPA1BD, SPA1CPL, SPSPBD
USE YOMPHY   , ONLY : LREASUR
USE YOMCT0   , ONLY : NCONF    ,LFPART2  ,LSPRT    ,LFBDAP,&
 & LNHDYN   ,NFRCORM   ,LARPEGEF_RDGP_INIT ,NPRTRV, NPRTRW 
USE YOMMP    , ONLY : MYSETW, MYSETV, NPRCIDS, NPROCM, MYPROC
USE YOMMPG   , ONLY : NPOSSP
USE YOMDYNA  , ONLY : LRWSDLR 
USE YOMCFU   , ONLY : LCUMFU   ,LREACFU
USE YOMXFU   , ONLY : LXFU     ,LREAXFU
USE SURFACE_FIELDS_MIX   , ONLY : NSURFL
USE YOM_YGFL , ONLY : YGFL, YQ
USE YOMGFL   , ONLY : GFL
USE YOMTAG   , ONLY :  MTAGDISTSP
USE YOMDIM   , ONLY : NFLEVG, NGPBLKS,  NFLEVL
USE MPL_MODULE  , ONLY : MPL_RECV, MPL_SEND, MPL_WAIT,JP_NON_BLOCKING_STANDARD
USE ELBC0B_MOD,ONLY : TEFRCL

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFIC
LOGICAL,INTENT(IN)            :: LDFIRST

!----------------------------------------------------------------------

LOGICAL :: LLEXIST  ,LLSPBDC

INTEGER(KIND=JPIM) :: IEFLS, IFILE, IHH, ISWAP
INTEGER(KIND=JPIM) :: ISENDREQ(NPRTRW-1), IR, ITAG, ISENDSETA, ISEND
INTEGER(KIND=JPIM) :: JR, JROC, IMSGLEN, IRECV
INTEGER(KIND=JPIM) :: MYSENDSET

LOGICAL :: LL_LDSPOR, LLINOR, LLSPOR, LLDATA
REAL(KIND=JPRB) :: ZSPOR(1)
REAL(KIND=JPRB) :: ZDUM(2)
REAL(KIND=JPRB) :: ZBUFS(2*NFLEVL)
REAL(KIND=JPRB) :: ZBUFR(2*NFLEVL)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: J1,J2,J3

!----------------------------------------------------------------------

#include "cormass3a.intfb.h"
#include "especrt.intfb.h"
#include "specfita.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "sugrcfu.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "sugrxfu.intfb.h"
#include "suspec.intfb.h"
#include "suspeca.intfb.h"
#include "set2pe.intfb.h"
#include "spnorm.intfb.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELSIRF',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------

#ifndef CNL
!-- All but Compute Node Linux (CNL ie. Cray XT), added S.Saarinen, 3Nov09
INQUIRE(FILE="atcp.alad",EXIST=LLEXIST)
IF (LLEXIST) THEN
  CALL SYSTEM("./atcp.alad")
ENDIF
#endif

!*    1. Read the spectral fields :
!        ------------------------

IF (LDFIRST) THEN
  IFILE=0
ELSE
  IF (KFIC == 0) THEN
!   ms: special LBC file for incremental DFI (-6h)
    IFILE=12
  ELSE
    IFILE=9
    IEFLS=KFIC-1
    IF (LBCINC) THEN
      IHH=NINT((REAL(IEFLS,KIND=JPRB)*TEFRCL)/3600._JPRB)
      WRITE(CETSTAMP,'(''+'',I4.4)') IHH
    ELSE
      WRITE(CETSTAMP,'(I3.3,''  '')') IEFLS
    ENDIF
  ENDIF
ENDIF

IF (KFIC /= 8.OR.NCONF /= 701) THEN
  IF (LFPART2) THEN
    CALL SPECFITA
    IF (LHOOK) CALL DR_HOOK('ELSIRF',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
  LLINOR=.TRUE.
  IF(LSPBDC .AND..NOT.LDFIRST) THEN
    CALL SUSPECA(91,LLDATA,SPVORBD,SPDIVBD,SPTBD,SPGFLBD,SPSPBD,ZSPOR,SPSPDBD, &
     & SPSVDBD,SPNHXBD,SPUBBD,SPVBBD,.FALSE.)
! Communicate SPUBBD and SPVBBD from the processor with NPOSSP(MYSETW)=1
!    to all the processors containing the same levels
    IR=0
    ITAG=MTAGDISTSP
    IF (NPOSSP(MYSETW) == 1) THEN
      ZBUFS(1:NFLEVL)=SPVORBD(1:NFLEVL,1)
      SPUBBD(1:NFLEVL)=SPVORBD(1:NFLEVL,1)
      SPVORBD(1:NFLEVL,1)=0._JPRB
      ZBUFS(NFLEVL+1:2*NFLEVL)=SPDIVBD(1:NFLEVL,1)
      SPVBBD(1:NFLEVL)=SPDIVBD(1:NFLEVL,1)
      SPDIVBD(1:NFLEVL,1)=0._JPRB
      DO JROC=1,NPRTRW-1
        ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
        CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
        IR=IR+1
        CALL MPL_SEND(ZBUFS,KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
           & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(IR),&
           & CDSTRING='ELSIRF:')
      ENDDO
      IF(IR > 0) THEN
        CALL MPL_WAIT(ZDUM,KREQUEST=ISENDREQ(1:IR),&
          & CDSTRING='ELSIRF:WAIT FOR SENDS')
      ENDIF
    ELSE
      CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
      CALL MPL_RECV(ZBUFR,KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
         & KOUNT=IMSGLEN,CDSTRING='ELSIRF:')
      SPUBBD(1:NFLEVL)=ZBUFR(1:NFLEVL)
      SPVBBD(1:NFLEVL)=ZBUFR(NFLEVL+1:2*NFLEVL)
    ENDIF
    IF(MOD(KFIC,2) == 1) THEN
      SPA3CPL(:,:,:,1)=SPA3BD(:,:,:)
      SPA2CPL(:,:,1) =SPA2BD(:,:)
      SPA1CPL(:,:,1) =SPA1BD(:,:)
    ELSE
      SPA3CPL(:,:,:,2)=SPA3BD(:,:,:)
      SPA2CPL(:,:,2) =SPA2BD(:,:)
      SPA1CPL(:,:,2) =SPA1BD(:,:)
    ENDIF
  ENDIF
  LLSPBDC=LSPBDC
  LSPBDC=.FALSE.
  CALL SUSPEC(SPA3,SPA2,SPA1,KFILE=IFILE,LDINOR=LLINOR,LDSPOR=LLSPOR,&
    &LDRDGRIDSP=LARPEGEF_RDGP_INIT)
  LSPBDC=LLSPBDC
  IF(NFRCORM /= 0) THEN
     CALL CORMASS3A
  ENDIF
ENDIF
IF(LDFIRST) CALL SPNORM(0)

!*    2. Read gridpoint fields :
!        ---------------------

IF (LREASUR.AND.LDFIRST.AND.NSURFL>0) THEN
  CALL SUGRIDF(IFILE,SPOR,LL_LDSPOR)
ENDIF
IF (LREACFU.AND.LCUMFU.AND.LDFIRST) THEN
  IF(LFBDAP) THEN
    CALL SUGRCFU(0)
  ELSE
    CALL SUGRCFU(6)
  ENDIF
ENDIF
IF (LREAXFU.AND.LXFU.AND.LDFIRST) THEN
  IF (LFBDAP) THEN
    CALL SUGRXFU(0)
  ELSE
    CALL SUGRXFU(7)
  ENDIF
ENDIF

!*    3. Read gridpoint upper air fields
!        -------------------------------

IF ( YGFL%NUMGPFLDS>0 ) THEN
  CALL SUGRIDU(IFILE)
ENDIF
!*    4. Convert PD,VD for NH runs
!        -------------------------
IF (LNHDYN) THEN
  IF (.NOT.LFPART2) THEN
    ! Inside the post-processing the variables are not scaled
    ! in order to remain independent from the model SI scheme.
    IF (LRWSDLR) CALL SPNH_CONV_PRHS(.FALSE.)
    CALL SPNH_CONV_NHVAR(.FALSE.)
  ENDIF
ENDIF
!*    5. Compute spectral coefficients of 'TV'
!        -------------------------------------

IF (LSPRT) THEN
  CALL ESPECRT(0)
ENDIF

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELSIRF',1,ZHOOK_HANDLE)
END SUBROUTINE ELSIRF
