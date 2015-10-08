SUBROUTINE STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDCONF)

!**** *STEPO_OOPS*  - Controls integration job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE INTEGRATION

!**   Interface.
!     ----------
!        *CALL* *STEPO_OOPS(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF           (in)
!   1   : configuration of IOPACK        IO handling
!   2+3 : configuration of (E)TRANSINVH  inverse transforms
!   4   : configuration of SCAN2M        grid point computations   (under SCAN2M*)
!   6   : configuration of OBS           comparison to observations(under SCAN2M*)
!   7+8 : configuration of (E)TRANSDIRH  direct transforms
!   9   : configuration of (E)SPC..      spectral space computations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   J.Hague      : 08-2013  Abreiviated version of STEPO for OOPS
!   R. El Khatib 02-Oct-2014 gp_model allocating large arrays on heap or stack
!   K. Yessad (July 2014): Move some variables.
!     F. Vana  05-Mar-2015  Support for single precision
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD,ONLY : FIELDS
USE MTRAJ_MOD ,ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : YRDYN
USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART, RVSTART, RTIMEF
USE YOMCT0   , ONLY : NCONF, LR2D, LOPDIS, LOBS, LOBSC1, LOBSREF,&
  & LELAM, NOPT_MEMORY
USE YOMRIP   , ONLY : YRRIP
USE YOMCT3   , ONLY : NSTEP
USE YOMLDDH  , ONLY : YRLDDH
USE YOMECTAB , ONLY : YECVAR
USE YOMVRTL  , ONLY : L131TL, LOBSTL
USE YOMCOAPHY, ONLY : YRCOAPHY
USE YOMSPSDT , ONLY : LSPSDT
USE YOMMP0   , ONLY : NPROC
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLAP   , ONLY : YRLAP
USE SPNG_MOD , ONLY : YRSPNG
USE YOMRLX   , ONLY : LRLXG
USE YOM_YGFL , ONLY : YGFL
USE YOMTRAJ  , ONLY : TRAJEC
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=) ,SPECTRAL_FIELD

!      -----------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)      :: YDGEOMETRY
TYPE(FIELDS),     INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ),      INTENT(INOUT) :: YDMTRAJ
CHARACTER(LEN=9), INTENT(IN)    :: CDCONF 
!      -----------------------------------------------------------
INTEGER(KIND=JPIM) :: IJUM
INTEGER(KIND=JPIM) :: JKGLO,ICEND,IBL
INTEGER(KIND=JPIM) :: IGPCOMP, JGFL

LOGICAL :: LLFGAT, LLCALL_POSDDH
LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point YDFIELDS%YRGFL%GFL

REAL(KIND=JPRB) :: ZJUM
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT

LOGICAL :: LL_DFISTEP=.FALSE. ! defined and set to .FALSE. for calls to SCAN2M
                              ! GP_MODEL in pre-cycle CY41 (Stephane MARTINEZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "opdis.intfb.h"
#include "scan2m.intfb.h"
#include "relaxgp.intfb.h"
#include "spcm.intfb.h"
#include "spnorm.intfb.h"
#include "ctvtot.intfb.h"
#include "gp_model_stack.intfb.h"
#include "gp_model_heap.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "transdirh.intfb.h"
#include "transinvh.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('STEPO_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDSPEC=>YDFIELDS%YRSPEC, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPHYINT=>YRCOAPHY%NPHYINT, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & LVOR=>YRDIMF%LVOR, NS2D=>YRDIMF%NS2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LFINDVSEP=>YRDYN%LFINDVSEP, NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, &
 & YT0=>YDGMV%YT0, YT1=>YDGMV%YT1, &
 & LHDOUFD=>YRLDDH%LHDOUFD, LHDOUFG=>YRLDDH%LHDOUFG, LHDOUFZ=>YRLDDH%LHDOUFZ, &
 & LHDOUP=>YRLDDH%LHDOUP, &
 & NBSETLEV=>YDMP%NBSETLEV, NBSETSP=>YDMP%NBSETSP, &
 & NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP, &
 & SD_VD=>YDSURF%SD_VD, SD_VF=>YDSURF%SD_VF, SD_VV=>YDSURF%SD_VV, &
 & SD_VX=>YDSURF%SD_VX, SD_WS=>YDSURF%SD_WS, SP_CI=>YDSURF%SP_CI, &
 & SP_CL=>YDSURF%SP_CL, SP_RR=>YDSURF%SP_RR, SP_SB=>YDSURF%SP_SB, &
 & SP_SG=>YDSURF%SP_SG, SP_X2=>YDSURF%SP_X2)
!      -----------------------------------------------------------
 
WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP '',I4)')NSTEP
CALL SPNORM(YDGEOMETRY,YDSPEC)
CALL GPNORM_GFL(YDGEOMETRY,YDGFL)

!--- set by updtim - called in propagate---- 
! RTDT=TSTEP
! TSPHY=MAX(RTDT,1.0_JPRB)
! RDTSA=0.5_JPRB*TSTEP/RA
! RDTSA2=RDTSA**2
! RDTS22=RDTSA2/2.0_JPRB
! RDTS62=RDTSA2/6._JPRB

!J---End---

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

LL_TST_GPGFL=(CDCONF(7:8) /= '00')

CALL USER_CLOCK(PELAPSED_TIME=ZWT,PTOTAL_CP=ZCT,PVECTOR_CP=ZVT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
IJUM=NINT(MAX(ZJUM/100._JPRB,1.0_JPRB))
IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0.OR.(NCONF == 1.OR.NCONF == 302))THEN
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO   '',A9)') NSTEP,CDCONF
ENDIF

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPO   ',ZCT,ZVT,ZWT,RSTART,RTIMEF)
ENDIF

LLFGAT=(NCONF == 1.OR.NCONF == 302).AND.(NSTOP <= 1).AND.(YECVAR%NTSLOTNO > 1).AND.LOBSC1

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  CALL ABOR1("STEPO_OOPS Not Coded for LELAM=T")
ELSE
  LLCPL=.FALSE.
ENDIF

!!! IF (NSTEP>0) THEN
IF (NSTEP>0 .OR. CDCONF(4:4)=="0") THEN

!     ------------------------------------------------------------------

!*       1.    IO (TRAJECTORY,POST-PROC.,RESTART)
!              ----------------------------------

!     ------------------------------------------------------------------

!*       2.    INVERSE TRANSFORMS.
!              -------------------

  IF(CDCONF(2:2) /= '0') THEN

    CALL TRANSINVH(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CDCONF,YDSPEC)

    IF (LRLXG .AND. NSTEP > 1) THEN
      CALL RELAXGP(YDGEOMETRY,YDGFL,YDGMV,YDSPEC)
    ENDIF  

    IF (LSPSDT.AND.(CDCONF(2:2)=='A')) THEN
      CALL ABOR1("STEPO_OOPS NOT CODED FOR LSPSDT.AND.(CDCONF(2:2)==A")
    ENDIF
  
  ENDIF ! CDCONF(2:2) /= '0'

ENDIF ! NSTEP>0

!     ------------------------------------------------------------------

!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF(CDCONF(3:7) /= '00000') THEN

  IF (CDCONF(4:4) == '0') THEN

    CALL SCAN2M(YDGEOMETRY,YDFIELDS, YDGMV5, CDCONF, LL_TST_GPGFL, LL_DFISTEP,&
     & YDSPEC, TRAJEC(NSTEP))
  ELSE
!J-------SCAN2M Replacement Start --------------------------------
    IF (NSTEP>0)THEN
      IF (CDCONF(3:3)=='A'.OR.CDCONF(3:3)=='B'.OR.CDCONF(3:3)=='1') THEN
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          CALL CTVTOT(YDGEOMETRY,1,ICEND,GMV(:,:,YT0%MT,IBL),GFL(:,:,:,IBL))
        ENDDO
!$OMP END PARALLEL DO
      ENDIF

    ENDIF ! NSTEP>0

    CALL GSTATS(8,0)
    IF (NOPT_MEMORY == 0) THEN
      CALL GP_MODEL_HEAP(YDGEOMETRY,YDFIELDS,CDCONF,LL_DFISTEP,TRAJEC(NSTEP))
    ELSE
      CALL GP_MODEL_STACK(YDGEOMETRY,YDFIELDS,CDCONF,LL_DFISTEP,TRAJEC(NSTEP))
    ENDIF
    CALL GSTATS(8,1)
!J---End---

    IGPCOMP=NGPTOT
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,JGFL)
    DO JKGLO=1,IGPCOMP,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
      DO JGFL=1,NUMFLDS
        IF(YCOMP(JGFL)%LGP.AND.YCOMP(JGFL)%LT1) THEN
          IF (YCOMP(JGFL)%NCOUPLING==0) THEN
            GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
             & YDGFL%GFLT1(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP1,IBL)
          ENDIF
        ENDIF
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

  ENDIF  ! CDCONF(4:4) /= '0'

  IF (NPROC > 1) THEN
    IF (LFINDVSEP) CALL ABOR1("STEPO_OOPS Not coded LFINDVSEP=T")
  ENDIF

ENDIF  ! CDCONF(3:7) /= '00000'

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

IF(LOBS.AND.(CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'V')&
   & .AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL)&
   & .AND..NOT.((LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))))) THEN  
  CALL ABOR1("STEPO_OOPS not coded for JO Computation")
ENDIF
!     ------------------------------------------------------------------

!*       5.    DIAGNOSTICS.
!              ------------

LLCALL_POSDDH=(NCONF == 1.OR.NCONF == 302)&
& .AND.(CDCONF(4:4) /= '0').AND.(CDCONF(4:4) /= 'X')&
& .AND.(LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP)&
& .AND.(NCURRENT_ITER == 0 .AND. NPHYINT == 0)
IF (LLCALL_POSDDH) THEN
! CALL ABOR1("STEPO_OOPS Not coded for LLCALL_POSDDH=T")
! IF (LLCALL_POSDDH) CALL POSDDH
ENDIF

!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(8:8) /= '0')THEN
  IF (LLCPL) THEN
    CALL ABOR1("STEPO_OOPS Not coded for LLCPL=T")
  ENDIF
  CALL TRANSDIRH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CDCONF, YDSPEC)
ENDIF ! CDCONF(8:8) /= '0'

!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF (CDCONF(9:9) /= '0') THEN

!J---Start---
   IF (LR2D) CALL ABOR1("STEPO_OOPS Not Coded for LR2D=T")
   IF (YRSPNG%LNSPONGE) CALL ABOR1("STEPO_OOPS NOT CODED FOR LNSPONGE=T")
   IF (LSPSDT) CALL ABOR1("STEPO_OOPS NOT CODED FOR LSPSDT=T")

   CALL SPCM(YDGEOMETRY,CDCONF(9:9),YRLAP,YDSPEC)
!J---End---

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPO_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE STEPO_OOPS
