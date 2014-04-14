SUBROUTINE SUEINIF(KFIC,LDFIRST,YDSP)

!**** *SUEINIF* - Read data. LAM version of SUINIF.
!     Purpose : Read initial and lateral boundary data from compacted files.
!     -------

!** Interface :
!   ----------
!              *CALL* *SUEINIF(KFIC,LDFIRST)*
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
!    Former name: ELSIRF (until CY39).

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
!    R. El Khatib   24-Oct-2008 Merge YEMOP and YOMOP, cleanings, LBCINC
!    K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!    K. Yessad (Nov 2012): new name SUEINIF.
!    R. El Khatib   21-Aug-2013 file inquiry by only 1 mpi task
!    B. Bochenek    04-Apr-2014 Phasing to CY40R2, Add optional YDSP
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOPH   , ONLY : CETSTAMP, LBCINC
USE YOMSP    , ONLY : SPOR ,SPA3 ,SPA2, SPA1
USE YOMPHY   , ONLY : LREASUR
USE YOMCT0   , ONLY : NCONF    ,LFPART2  ,LSPRT    ,LFBDAP,&
 & LNHDYN   ,NFRCORM   ,LARPEGEF_RDGP_INIT  
USE YOMDYNA  , ONLY : LRWSDLR 
USE YOMCFU   , ONLY : LCUMFU   ,LREACFU
USE YOMXFU   , ONLY : LXFU     ,LREAXFU
USE SURFACE_FIELDS_MIX   , ONLY : NSURFL
USE YOM_YGFL , ONLY : YGFL
USE ELBC0B_MOD,ONLY : TEFRCL
USE YOMMP0   , ONLY : MYPROC
USE MPL_MODULE, ONLY: MPL_BARRIER
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFIC
LOGICAL,INTENT(IN)            :: LDFIRST
TYPE(spectral_field), OPTIONAL, INTENT(INOUT)  :: YDSP

!----------------------------------------------------------------------

LOGICAL :: LLEXIST

INTEGER(KIND=JPIM) :: IEFLS, IFILE, IHH

LOGICAL :: LL_LDSPOR, LLINOR, LLSPOR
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

IF (LHOOK) CALL DR_HOOK('SUEINIF',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------

IF (MYPROC == 1) THEN
  INQUIRE(FILE="atcp.alad",EXIST=LLEXIST)
  IF (LLEXIST) THEN
    CALL SYSTEM("./atcp.alad")
  ENDIF
ENDIF
CALL MPL_BARRIER(CDSTRING='SUEINIF:')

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
    IF (LHOOK) CALL DR_HOOK('SUEINIF',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
  LLINOR=.TRUE.
  IF(PRESENT(YDSP)) THEN
    CALL SUSPEC(YDSP%SP3D,YDSP%SP2D,YDSP%SP1D,KFILE=IFILE,LDINOR=LLINOR,LDSPOR=LLSPOR,LDRDGRIDSP=LARPEGEF_RDGP_INIT)
  ELSE
    CALL SUSPEC(SPA3,SPA2,SPA1,KFILE=IFILE,LDINOR=LLINOR,LDSPOR=LLSPOR,LDRDGRIDSP=LARPEGEF_RDGP_INIT)
  ENDIF
  IF(NFRCORM /= 0) THEN
     CALL CORMASS3A
  ENDIF
ENDIF

!*    2. Read gridpoint fields :
!        ---------------------

IF (LREASUR.AND.LDFIRST.AND.NSURFL>0) THEN
  IF(PRESENT(YDSP)) THEN
    CALL SUGRIDF(IFILE,YDSP%OROG,LL_LDSPOR)
  ELSE
    CALL SUGRIDF(IFILE,SPOR,LL_LDSPOR)
  ENDIF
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
  IF(PRESENT(YDSP)) THEN
    CALL ESPECRT(0,YDSP=YDSP)
  ELSE
    CALL ESPECRT(0)
  ENDIF
ENDIF

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEINIF',1,ZHOOK_HANDLE)
END SUBROUTINE SUEINIF
