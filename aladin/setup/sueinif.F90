SUBROUTINE SUEINIF(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,KFIC,LDFIRST,YDSP)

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
!    R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!    R. El Khatib 13-03-2015 script for real time coupling as variable CSCRIPT_LAMRTC
!    B. Bochenek (Apr 2015): Phasing: move some variables.
!    O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now pass
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOPH   , ONLY : YROPH
USE YOMPHY   , ONLY : YRPHY
USE YOMCT0   , ONLY : NCONF    ,LSPRT    ,LFBDAP, CSCRIPT_LAMRTC, &
 & LNHDYN   ,NFRCORM   ,LARPEGEF_RDGP_INIT  
USE YOMDYNA  , ONLY : LRWSDLR 
USE YOMCFU   , ONLY : YRCFU
USE YOMXFU   , ONLY : YRXFU
USE YOM_YGFL , ONLY : YGFL
USE ELBC0B_MOD,ONLY : YRELBC0B
USE YOMMP0   , ONLY : MYPROC
USE MPL_MODULE, ONLY: MPL_BARRIER
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN) :: KFIC
LOGICAL,INTENT(IN)            :: LDFIRST
TYPE(SPECTRAL_FIELD), INTENT(INOUT)  :: YDSP
!----------------------------------------------------------------------
LOGICAL :: LLEXIST

INTEGER(KIND=JPIM) :: IEFLS, IFILE, IHH

LOGICAL :: LL_LDSPOR, LLINOR, LLSPOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "cormass3a.intfb.h"
#include "especrt.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "sugrcfu.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "sugrxfu.intfb.h"
#include "suspec.intfb.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEINIF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(LREASUR=>YRPHY%LREASUR, CETSTAMP=>YROPH%CETSTAMP, &
 & LBCINC=>YROPH%LBCINC, LCUMFU=>YRCFU%LCUMFU, LREACFU=>YRCFU%LREACFU, &
 & LXFU=>YRXFU%LXFU, LREAXFU=>YRXFU%LREAXFU )

!----------------------------------------------------------------------

IF (MYPROC == 1) THEN
  IF (CSCRIPT_LAMRTC /= ' ') THEN
    INQUIRE(FILE=TRIM(CSCRIPT_LAMRTC),EXIST=LLEXIST)
    IF (LLEXIST) THEN
      CALL SYSTEM(TRIM(CSCRIPT_LAMRTC))
    ENDIF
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
      IHH=NINT((REAL(IEFLS,KIND=JPRB)*YRELBC0B%TEFRCL)/3600._JPRB)
      WRITE(CETSTAMP,'(''+'',I4.4)') IHH
    ELSE
      WRITE(CETSTAMP,'(I3.3,''  '')') IEFLS
    ENDIF
  ENDIF
ENDIF

IF (KFIC /= 8.OR.NCONF /= 701) THEN
  LLINOR=.TRUE.
  CALL SUSPEC(YDGEOMETRY,YDGFL,YDGFL5,YDSP,KFILE=IFILE,LDINOR=LLINOR,LDSPOR=LLSPOR,LDRDGRIDSP=LARPEGEF_RDGP_INIT)
  IF(NFRCORM /= 0) THEN
     CALL CORMASS3A(YDGEOMETRY,YDSP)
  ENDIF
ENDIF

!*    2. Read gridpoint fields :
!        ---------------------

IF (LREASUR.AND.LDFIRST.AND.YDSURF%NSURFL>0) THEN
  CALL SUGRIDF(YDGEOMETRY,YDSURF,IFILE,YDSP%OROG,LL_LDSPOR)
ENDIF
IF (LREACFU.AND.LCUMFU.AND.LDFIRST) THEN
  IF(LFBDAP) THEN
    CALL SUGRCFU(YDGEOMETRY,0)
  ELSE
    CALL SUGRCFU(YDGEOMETRY,6)
  ENDIF
ENDIF
IF (LREAXFU.AND.LXFU.AND.LDFIRST) THEN
  IF (LFBDAP) THEN
    CALL SUGRXFU(YDGEOMETRY,0)
  ELSE
    CALL SUGRXFU(YDGEOMETRY,7)
  ENDIF
ENDIF

!*    3. Read gridpoint upper air fields
!        -------------------------------

IF ( YGFL%NUMGPFLDS>0 ) THEN
  CALL SUGRIDU(YDGEOMETRY,YDGFL,IFILE)
ENDIF

!*    4. Convert PD,VD for NH runs
!        -------------------------
IF (LNHDYN) THEN
  IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,.FALSE.)
  CALL SPNH_CONV_NHVAR(YDGEOMETRY,.FALSE.)
ENDIF
!*    5. Compute spectral coefficients of 'TV'
!        -------------------------------------

IF (LSPRT) THEN
  CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,0,YDSP=YDSP)
ENDIF

!----------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEINIF',1,ZHOOK_HANDLE)
END SUBROUTINE SUEINIF

