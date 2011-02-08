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
!        V. Ivanovici

!   Modifications.
!   -------------
!        Original : 92-06-30
!        Modified : V. Ducrocq 92-07-16 (some little bugs)
!        Modified : R. Bubnova 95-02-14 (if LBC, do not read surface
!                                       variables: they are not coupled)
!        Checked  : 95-06-04  F90-LD
!        Modified : R. ElKhatib 95-09-12 (read fluxes if needed)
!        Modified : R. ElKhatib 96-01-08 (dirty tempo trick LFPART2)
!ms      Modified : M. Siroka 97-05-?? (incremental DFI => special LBC)
!        Modified : P. LeMoigne 98-04-16 (call to sugridf with KFIC)
!        Modified : R. ElKhatib 98-04-01 (Remove useless communications)
!        Modified : P. Neytchev 98-06-26 (add Ozone in call to SUSPEC)
!        Modified : R. ElKhatib 98-12-16 (emulate SUGRIDU)
!        Modified : anonymous   99-02-11 (for canari, do not read 3D fields)
!        Modified : R. ElKhatib 99-07-29 IFILE for SUSPEC etc
!        Modified : P. Smolikova 02-09-30 (interface to SUSPEC for d4 in NH)
!        R. El Khatib : 02-02-19 SPECFITA rewritten
!        Modified : G. Hello 03-09-19 call to gnhpdvdconv with LNHDYN
!        Modified : G. Radnoti 03-10-02 LGPUA replaced by YGFL%NUMGPFLDS>0 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   21-Feb-2006 Changed call to SUSPEC
!        A.Bogatchev   20-Oct-2006 replaced NGP wtih  NSURFL
!        Modified : A. Alias  07-03 Mass correction in ALADIN
!        R. ElKhatib   24-Oct-2008 Merge YEMOP and YOMOP, cleanings, LBCINC
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOP    , ONLY : CETSTAMP, LBCINC
USE YOMSP    , ONLY : SPOR ,SPA3 ,SPA2, SPA1
USE YOMSP_PTRS , ONLY : MSPTR_SP
USE YOMPHY   , ONLY : LREASUR
USE YOMCT0   , ONLY : NCONF    ,LFPART2  ,LSPRT    ,LFBDAP,&
 & LNHDYN   ,NFRCORM   ,LARPEGEF_RDGP_INIT  
USE YOMDYNA  , ONLY : LRWSDLR 
USE YOMCFU   , ONLY : LCUMFU   ,LREACFU
USE YOMDIM   , ONLY : LNOEXTZ
USE YOMXFU   , ONLY : LXFU     ,LREAXFU
USE SURFACE_FIELDS_MIX   , ONLY : NSURFL
USE YOM_YGFL , ONLY : YGFL
USE YEMDYN   , ONLY : TEFRCL

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFIC
LOGICAL,INTENT(IN)            :: LDFIRST

!----------------------------------------------------------------------

LOGICAL :: LLEXIST

INTEGER(KIND=JPIM) :: IEFLS, IFILE, IHH

LOGICAL :: LL_LDINOR, LL_LDSPOR, LLINOR, LLSPOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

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
  CALL SUSPEC(SPA3,SPA2,SPA1,KFILE=IFILE,LDINOR=LLINOR,LDSPOR=LLSPOR,LDRDGRIDSP=LARPEGEF_RDGP_INIT)
  IF(NFRCORM /= 0) THEN
     CALL CORMASS3A
  ENDIF
ENDIF

!*    2. Read gridpoint fields :
!        ---------------------

IF (LREASUR.AND.LDFIRST.AND.NSURFL>0) THEN
  CALL SUGRIDF(IFILE,SPOR,LL_LDINOR,LL_LDSPOR)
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
