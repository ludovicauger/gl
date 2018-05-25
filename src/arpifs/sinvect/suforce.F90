SUBROUTINE SUFORCE(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *SUFORCE*   - Routine to initialize forcing SV arrays 

!     Purpose.
!     --------
!           Initialize forcing SV arrays 
!**   Interface.
!     ----------
!        *CALL* *SUFORCE

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMLCZ

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Authors.
!     -------
!        Jan Barkmeijer  *ECMWF*
!        Original : 2000.10.01

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        K. Yessad (July 2014): Move some variables.
!        A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS

!     -----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NPROMA, NGPBLKS
USE YOMDIMV  , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : NSTART, NCONF
USE YOMLCZ   , ONLY : GPFORCEU, GPFORCEV, GPFORCET, GPFORCEQ, GPFORCESP, &
 & YSPFORCE, YFORINC, LFORCEWR  
USE YOMOPH   , ONLY : CFNGSH
USE STOPH_MIX, ONLY : LFORCENL 
USE YOMSP    , ONLY : SPA3,SPA2,SPA1
USE YOM_YGFL , ONLY : YGFL
USE CONTROL_VECTORS
USE YOMSP,     ONLY : SPA3
USE VARBC_CLASS, ONLY : CLASS_VARBC

!     -----------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

CHARACTER (LEN = 16) ::  CLFILE
CHARACTER (LEN = 16) ::  CFNGSHO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------------

#include "readvec.intfb.h"
#include "stepo.intfb.h"
#include "sualspa.intfb.h"
#include "suspec.intfb.h"
#include "sugridu.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm_gfl.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFORCE',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NSTART=>YRRIP%NSTART, &
 & LFORCENL=>YRSTOPH%LFORCENL)

!     ------------------------------------------------------------------

ALLOCATE(GPFORCEU(NPROMA,NFLEVG,NGPBLKS,NSTART:1))
ALLOCATE(GPFORCEV(NPROMA,NFLEVG,NGPBLKS,NSTART:1))
ALLOCATE(GPFORCET(NPROMA,NFLEVG,NGPBLKS,NSTART:1))
ALLOCATE(GPFORCEQ(NPROMA,NFLEVG,NGPBLKS,NSTART:1))
ALLOCATE(GPFORCESP(NPROMA,NGPBLKS,NSTART:1))

GPFORCEU(:,:,:,:)=0.0_JPRB
GPFORCEV(:,:,:,:)=0.0_JPRB
GPFORCET(:,:,:,:)=0.0_JPRB
GPFORCEQ(:,:,:,:)=0.0_JPRB
GPFORCESP(:,:,:) =0.0_JPRB

WRITE(NULOUT,9990) 'GPFORCEU ',SIZE(GPFORCEU),SHAPE(GPFORCEU)
WRITE(NULOUT,9990) 'GPFORCEV ',SIZE(GPFORCEV),SHAPE(GPFORCEV)
WRITE(NULOUT,9990) 'GPFORCET ',SIZE(GPFORCET),SHAPE(GPFORCET)
WRITE(NULOUT,9990) 'GPFORCEQ ',SIZE(GPFORCEQ),SHAPE(GPFORCEQ)  
WRITE(NULOUT,9990) 'GPFORCESP ',SIZE(GPFORCESP),SHAPE(GPFORCESP)

! spectral array used in adjoint integration
IF(.NOT.LFORCENL) THEN
  CALL ALLOCATE_CTLVEC(YSPFORCE)
  CALL ALLOCATE_CTLVEC(YFORINC)
  YSPFORCE=0.0_JPRB
  YFORINC=0.0_JPRB

  WRITE(NULOUT,9990) 'YSPFORCE  ',YSPFORCE%NSIZEL
ENDIF

IF (LFORCENL) THEN
  WRITE(NULOUT,*) 'READ FORCING'
  IF (.NOT.LELAM) THEN
    CLFILE = 'perturb'
    CALL READVEC (CLFILE,LDJB=.FALSE.,LD_READ_O3=.FALSE.)
  ELSE
    call spnorm(0)
    IF (NCONF == 1) THEN
      CALL SUSPEC(SPA3,SPA2,SPA1,KFILE=7)
      IF ( YGFL%NUMGPFLDS>0 ) THEN
        CALL SUGRIDU(7)
      ENDIF
    ELSE
      CFNGSHO=CFNGSH
      CFNGSH(6:9)='FORC'
      CALL SUSPEC(SPA3,SPA2,SPA1,KFILE=1)
      IF ( YGFL%NUMGPFLDS>0 ) THEN
        CALL SUGRIDU(1)
      ENDIF
      CFNGSH=CFNGSHO
    ENDIF
    call spnorm(0)
    call gpnorm_gfl
  ENDIF
  LFORCEWR=.TRUE.
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,'0AA000000', SPA3,YDVARBC)
  LFORCEWR=.FALSE.
  CALL SUALSPA
  WRITE(NULOUT,*) 'FORCING READ'
ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFORCE',1,ZHOOK_HANDLE)
END SUBROUTINE SUFORCE
