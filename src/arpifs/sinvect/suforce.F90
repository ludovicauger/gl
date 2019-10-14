SUBROUTINE SUFORCE(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)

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
!        A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!        O. Marsden   August 2016  Removed use of SPA3

!     -----------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM, NCONF
USE YOMLUN   , ONLY : NULOUT   
USE YOMLCZ   , ONLY : GPFORCEU, GPFORCEV, GPFORCET, GPFORCEQ, GPFORCESP,&
<<<<<<< HEAD
 & YSPFORCE, YFORINC, LFORCEWR  
USE YOMOPH0  , ONLY : CFNGSH
USE STOPH_MIX, ONLY : YRSTOPH
#ifdef HIRLAM_SPTD
USE YOMSP    , ONLY : SPA3,SPA2,SPA1
#endif
USE YOM_YGFL , ONLY : YGFL
USE CONTROL_VECTORS
USE YOMSP,     ONLY : SPA3
=======
 & YSPFORCE, LFORCEWR  
USE CONTROL_VECTORS_MOD
>>>>>>> mf-CY46T1_bf.02
USE VARBC_CLASS, ONLY : CLASS_VARBC

!     -----------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to STEPO
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL

CHARACTER (LEN = 16) ::  CLFILE
CHARACTER (LEN = 16) ::  CFNGSHO
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif


!     -----------------------------------------------------------------

#include "readvec.intfb.h"
#include "stepo.intfb.h"
#include "suspec.intfb.h"
#include "sugridu.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm_gfl.intfb.h"
!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFORCE',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDSTOPH=>YDMODEL%YRML_PHY_STOCH%YRSTOPH,YDRIP=>YDMODEL%YRML_GCONF%YRRIP)

ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NSTART=>YDRIP%NSTART, &
 & LFORCENL=>YDSTOPH%LFORCENL)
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
  WRITE(NULOUT,*) 'APPLY FORCING'
<<<<<<< HEAD
  IF (.NOT.LELAM) THEN
    CLFILE = 'perturb'
    CALL READVEC (YDGEOMETRY,CLFILE,LDJB=.FALSE.,LD_READ_O3=.FALSE.)
  ELSE
#ifdef HIRLAM_SPTD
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
#endif
  ENDIF
=======
  CLFILE = 'perturb'
  CALL READVEC(YDGEOMETRY,CLFILE,LDJB=.FALSE.,LD_READ_O3=.FALSE.,YDSP3=YDFIELDS%YRSPEC)
>>>>>>> mf-CY46T1_bf.02
  LFORCEWR=.TRUE.
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0AA000000')
  LFORCEWR=.FALSE.
  WRITE(NULOUT,*) 'FORCING READ'
ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFORCE',1,ZHOOK_HANDLE)
END SUBROUTINE SUFORCE
