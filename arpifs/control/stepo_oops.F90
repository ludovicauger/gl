SUBROUTINE STEPO_OOPS(CDCONF,YLSPEC)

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
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : NCURRENT_ITER, TSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART, RVSTART, RTIMEF
USE YOMCT0   , ONLY : NCONF, NSTART, NSTOP, LR2D, LOPDIS, &
 & LCANARI, LOBS, LOBSC1, LOBSREF, LELAM, LRUBC
USE YOMCT3   , ONLY : NSTEP
USE YOMLDDH  , ONLY : LHDOUFG, LHDOUFZ, LHDOUFD, LHDOUP, LRSIDDH, LRHDDDH
USE YOMECTAB , ONLY : YECVAR
USE YOMVRTL  , ONLY : L131TL, LOBSTL
USE YOMCOAPHY, ONLY : NPHYINT
USE YOMSPSDT , ONLY : LSPSDT, YGPSDT
USE YOMSP    , ONLY : SPVOR_FLT,  SPDIV_FLT
USE YOMMP0   , ONLY : MYSETV, MYPROC, NPROC
USE YOMDIMF  , ONLY : LVOR, NS3D, NS2D
USE YOMCST,    ONLY : RA
USE YOMJFH,    ONLY : N_VMASS
USE YOMDYNA   ,ONLY : LGRADSP
USE YOMMP    , ONLY : YRMP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : YRLAP
USE SPECTRAL_ARP_MOD ,    ONLY : EVOLVE_ARP, SUM_ARPS, SET_SEED_ARP
!USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=) ,SPECTRAL_NORM, SPECTRAL_FIELD, allocate_spec, deallocate_spec
USE SPECTRAL_FIELDS_MOD
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD, CLIP_GRID
USE ELBC0A_MOD,ONLY : NECRIPL, NECOTL, LESPCPL, NEFRSPCPL
USE ELBC0B_MOD,ONLY : LECOBI
USE SPNG_MOD , ONLY : LNSPONGE
USE YOMGMV   , ONLY : GMV, GMVS, GMVT1, GMVT1S, YT0, YT1
USE YOMGFL   , ONLY : GFL, GFLT1
USE SURFACE_FIELDS_MIX, ONLY : &
 & SP_SB, SP_SG, SP_RR, SP_CL, SP_X2, SP_CI, SD_WS, SD_VD, SD_VX, SD_VF, SD_VV
USE YOMGEM   , ONLY : YRGEM
USE YOMSEP   , ONLY : NVSEPC, NVSEPL, LFINDVSEP
USE MPL_MODULE, ONLY : MPL_ALLREDUCE
USE YOMRLX   , ONLY : LRLXG
USE YOM_YGFL , ONLY : YGFL, YGFLC
USE YOMTRAJ  , ONLY : TRAJEC

!      -----------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!      -----------------------------------------------------------

INTEGER(KIND=JPIM) :: ISPEC2, ISPEC2V
INTEGER(KIND=JPIM) :: IJUM
INTEGER(KIND=JPIM) :: ISEED, ISEEDX
INTEGER(KIND=JPIM) :: JKGLO,ICEND,IBL
INTEGER(KIND=JPIM) :: IGPCOMP, JGFL, IST
INTEGER(KIND=JPIM) :: IOFF, IDIM3
INTEGER(KIND=JPIM) :: IVSETSC(1)
REAL(KIND=JPRB) :: ZSP(1,YRDIM%NSPEC2)
INTEGER, EXTERNAL :: OMP_GET_MAX_THREADS
TYPE(SPECTRAL_FIELD) :: YLSPEC

LOGICAL :: LLFGAT, LLCALL_POSDDH
LOGICAL,SAVE :: LLRESP=.FALSE.
LOGICAL :: LLESPCL      ! do spectral nudging in LAM models
LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point GFL

REAL(KIND=JPRB) :: ZCT, ZJUM, ZVT, ZWT
REAL(KIND=JPRB), DIMENSION(YGPSDT%NG2D) :: ZMIN2D, ZMAX2D

LOGICAL :: LJPRNT=.TRUE.
LOGICAL :: LL_DFISTEP=.FALSE. ! defined and set to .FALSE. for calls to SCAN2M &
                              ! GP_MODEL in pre-cycle CY41 (Stephane MARTINEZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "opdis.intfb.h"
#include "scan2m.intfb.h"
#include "relaxgp.intfb.h"
#include "inv_trans.h"
#include "dir_trans.h"
#include "spcm.intfb.h"
#include "spnorm.intfb.h"
#include "ctvtot.intfb.h"
#include "gp_model.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "transinvh_oops.intfb.h"

!      -----------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NBSETLEV=>YRMP%NBSETLEV, NBSETSP=>YRMP%NBSETSP)
IF (LHOOK) CALL DR_HOOK('STEPO_OOPS',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------
 
LJPRNT=(MYPROC==1 .and. LJPRNT)

if(ljprnt) write(0,*) 'JJJ STEPO_OOPS Atart: Call SPNORM'
if(ljprnt) write(NULOUT,*) 'JJJ STEPO_OOPS Start: Call SPNORM'
CALL SPNORM(0,YLSPEC)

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

if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call USER_CLOCK, NSTEP=",NSTEP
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
  if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call OPDIS"
  CALL OPDIS(CDCONF,'STEPO   ',ZCT,ZVT,ZWT,RSTART,RTIMEF)
ENDIF

LLFGAT=(NCONF == 1.OR.NCONF == 302).AND.(NSTOP <= 1).AND.(YECVAR%NTSLOTNO > 1).AND.LOBSC1

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  if(ljprnt) write(0,*) "JJJ STEP0_OOPS: Not coded for LELAM=T, LELAM=",LELAM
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

    if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call TRANSINVH_OOPS"
    CALL TRANSINVH_OOPS(CDCONF,YLSPEC)

    !--------
    ! Relaxation
    IF (LRLXG .AND. NSTEP > 1) THEN
      if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call RELAXGP"
      CALL RELAXGP
    ENDIF  

    IF (LSPSDT.AND.(CDCONF(2:2)=='A')) THEN
      if(ljprnt) write(0,*) "JJJ STEPO_OOPS NOT CODED FOR LSPSDT.AND.CDCONF(2:2)==A, LSPSDT,CDCONF(2:2)=",LSPSDT,CDCONF(2:2)
      call abor1("STEPO_OOPS NOT CODED FOR LSPSDT.AND.(CDCONF(2:2)==A")
    ENDIF
  
  ENDIF ! CDCONF(2:2) /= '0'

ENDIF ! NSTEP>0

!     ------------------------------------------------------------------

!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF(CDCONF(3:7) /= '00000') THEN

  IF (CDCONF(4:4) == '0') THEN

    if(ljprnt) write(0,*) "JJJ STEPO_OOPS: Call SCAN2M, CDCONF, LL_TST_GPGFL=",CDCONF,LL_TST_GPGFL
    CALL SCAN2M(CDCONF,LL_TST_GPGFL,LL_DFISTEP, &
     & GMV,GMVS,GFL, &
     & SP_SB,SP_SG,SP_RR,SP_CL,SP_X2,SP_CI,SD_WS,SD_VD,SD_VX,SD_VF,SD_VV, &
     & TRAJEC(NSTEP))
  ELSE
!J-------SCAN2M Replacement Start --------------------------------
    IF (NSTEP>0)THEN
      IF (CDCONF(3:3)=='A'.OR.CDCONF(3:3)=='B'.OR.CDCONF(3:3)=='1') THEN
        if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call CTVTOT loop"
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          CALL CTVTOT(1,ICEND,GMV(:,:,YT0%MT,IBL),GFL(:,:,:,IBL))
        ENDDO
!$OMP END PARALLEL DO
      ENDIF

    ENDIF ! NSTEP>0

    if(ljprnt) write(0,*) "JJJ STEPO_OOPS Pre GP_MODEL Call GPNORM_GFL"
    CALL GPNORM_GFL()
    ! IF(NSTEP>0) CALL GMVCHK("STEPO Pre GP_MODEL  ")
    ! IF(NSTEP>0) CALL GFLCHK("STEPO Pre GP_MODEL  ")

    CALL GSTATS(8,0)
    if(ljprnt) write(0,*) "JJJ STEPO_OOPS Pre GP_MODEL: Call SPNORM,GPNORM_GLF"
    if(ljprnt) write(NULOUT,*) "JJJ STEPO_OOPS Pre GP_MODEL: Call SPNORM,GPNORM_GFL"
    CALL SPNORM(0,YLSPEC)
    CALL GPNORM_GFL()
    if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call GP_MODEL"
    CALL GP_MODEL(CDCONF,LL_DFISTEP,TRAJEC(NSTEP))
    CALL GSTATS(8,1)
    ! LL_GP_DONE = .TRUE1.

    if(ljprnt) write(0,*) "JJJ STEPO_OOPS Post GP_MODEL: Call SPNORM"
    if(ljprnt) write(NULOUT,*) "JJJ STEPO_OOPS Post GP_MODEL: Call SPNORM"
    CALL SPNORM(0,YLSPEC)
    if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call GPNORM_GFL"
    CALL GPNORM_GFL()
    ! call gmvchk("STEPO Post GP_MODEL ")
    ! call gflchk("STEPO Post GP_MODEL ")
!J---End---

    IGPCOMP=NGPTOT
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,JGFL)
    DO JKGLO=1,IGPCOMP,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LGP.AND.YGFLC(JGFL)%LT1) THEN
          IF (YGFLC(JGFL)%NCOUPLING==0) THEN
            GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL) = &
             & GFLT1(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP1,IBL)
          ENDIF
        ENDIF
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

  ENDIF  ! CDCONF(4:4) /= '0'

  IF (NPROC > 1) THEN
    IF (LFINDVSEP) THEN
      if(ljprnt) write(0,*) "JJJ STEPO_OOPS Not coded for LFINDVSEP=T"
      CALL ABOR1("STEPO_OOPS Not coded LFINDVSEP=T")
    ENDIF
  ENDIF

ENDIF  ! CDCONF(3:7) /= '00000'

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

IF(LOBS.AND.(CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'V')&
   & .AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL)&
   & .AND..NOT.((LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))))) THEN  
  if(ljprnt) write(0,*) "JJJ STEPO_OOPS not coded for JO Computation"
  CALL ABOR1("STEPO_OOPS not coded for JO Computation")
ENDIF
!     ------------------------------------------------------------------

!*       5.    DIAGNOSTICS.
!              ------------

LLCALL_POSDDH=(NCONF == 1.OR.NCONF == 302)&
 &.AND.(CDCONF(4:4) /= '0').AND.(CDCONF(4:4) /= 'X')&
 &.AND.(LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP)&
 &.AND.(NCURRENT_ITER == 0 .AND. NPHYINT == 0)
IF (LLCALL_POSDDH) THEN
  if(ljprnt) write(0,*) "JJJ STEPO_OOPS Bypassing  CALL POSDDH, LLCALL_POSDDH=",LLCALL_POSDDH
! CALL ABOR1("STEPO_OOPS Not coded for LLCALL_POSDDH=T")
! IF (LLCALL_POSDDH) CALL POSDDH
ENDIF

!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------
if(ljprnt) write(0,*) "JJJ STEPO_OOPS Pre Transforms: Call SPNORM"
if(ljprnt) write(NULOUT,*) "JJJ STEPO_OOPS Pre Transforms: Call SPNORM"
CALL SPNORM(0,YLSPEC)

IF(CDCONF(8:8) /= '0')THEN
  IF (LLCPL) THEN
    if(ljprnt) write(0,*) "JJJ STEPO_OOPS Not coded for LLCPL=T"
    CALL ABOR1("STEPO_OOPS Not coded for LLCPL=T")
  ENDIF

!J------TRANSDIRH replacement Start-------------------------
! CALL TRANSDIRH(CDCONF)
! goto 98

  IVSETSC(1) = NBSETSP
  IF(NBSETSP == MYSETV) THEN
    IST = 1
  ELSE
    IST = 0
  ENDIF
  IF(YGFL%NUMSPFLDS1 > 0) THEN
    IOFF  = YGFL%NUMFLDS1-YGFL%NUMSPFLDS1
    IDIM3 = YGFL%NUMSPFLDS1
  ENDIF
  IF (YT1%NDIM<=2) THEN
    if(ljprnt) write(0,*) "JJJ STEPO: DIR_TRANS only coded if YT1%NDIM>2, YT1%NDIM=",YT1%NDIM
    call abor1("DIR TRANS NOT CODED FOR YT1%NDIM<=2")
  ELSE
    IF(LGRADSP ) THEN
      if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call DIR_TRANS"
      CALL DIR_TRANS(PSPVOR=SPVOR_FLT,PSPDIV=SPDIV_FLT,KVSETUV=NBSETLEV,&
       &KPROMA=NPROMA,PGPUV=GMV(:,:,YT0%MSGRTL:YT0%MSGRTM,:))
    ENDIF
    IF (YGFL%NUMSPFLDS1.ne.0) THEN
      ! CALL ABOR1("DIR TRANS NOT CODED FOR YGFL%NUMSPFLDS1.ne.0")
      CALL DIR_TRANS(PSPVOR=YLSPEC%VOR,PSPDIV=YLSPEC%DIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=YLSPEC%HV,&
       & PSPSC3B=YLSPEC%GFL,&
       & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
       & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
       & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
       & PGP3A=GMVT1(:,:,3:YT1%NDIM,:),&
       & PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:))
    ELSE
      CALL DIR_TRANS(PSPVOR=YLSPEC%VOR,PSPDIV=YLSPEC%DIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=YLSPEC%HV,&
       & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
       & KVSETSC3A=NBSETLEV,&
         & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
         & PGP3A=GMVT1(:,:,3:YT1%NDIM,:))
    ENDIF
  ENDIF
  IF(NBSETSP == MYSETV) THEN
    YLSPEC%SP(:) = ZSP(IST,:)
  ENDIF
 98 continue
!J------TRANSDIRH replacement End-------------------------

ENDIF ! CDCONF(8:8) /= '0'

!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF (CDCONF(9:9) /= '0') THEN

!J---Start---
   IF(LR2D) THEN
     if(ljprnt) write(0,*) "JJJ STEP0_OOPS: Not coded for LR2D=T, LR2D=",LR2D
     CALL ABOR1("STEPO_OOPS Not Coded for LR2D=T")
   ENDIF
   IF(LNSPONGE) THEN
     if(ljprnt) write(0,*) "JJJ STEP0_OOPS: Not coded for LNSPONGE=T, LNSPONGE=",LNSPONGE
     CALL ABOR1("STEPO_OOPS NOT CODED FOR LNSPONGE=T")
   ENDIF
   IF(LSPSDT) THEN
     if(ljprnt) write(0,*) "JJJ STEP0_OOPS: Not coded for LSPSDT=T, LSPSDT=",LSPSDT
     CALL ABOR1("STEPO_OOPS NOT CODED FOR LSPSDT=T")
   ENDIF

   if(ljprnt) write(0,*) "JJJ STEPO_OOPS Pre SPCM: Call SPNORM,"
   if(ljprnt) write(NULOUT,*) "JJJ STEPO_OOPS Pre SPCM: Call SPNORM"
   CALL SPNORM(0,YLSPEC)
       
   if(ljprnt) write(0,*) "JJJ STEPO_OOPS Call SPCM"
   CALL SPCM(CDCONF(9:9),YRLAP,YLSPEC)

   if(ljprnt) write(0,*) "JJJ STEPO_OOPS End IF: Call SPNORM,"
   if(ljprnt) write(NULOUT,*) "JJJ STEPO_OOPS End IF: Call SPNORM"
   CALL SPNORM(0,YLSPEC)
   ! CALL DEALLOCATE_SPEC(YLSPEC)
!J---End---

ENDIF

if(ljprnt) write(0,*) "JJJ STEPO_OOPS End: Call SPNORM, GPNORM_GFL"
if(ljprnt) write(NULOUT,*) "JJJ STEPO_OOPS End: Call SPNORM, GPNORM_GFL"
CALL SPNORM(0,YLSPEC)
CALL GPNORM_GFL()
! CALL GMVCHK("STEPO End           ")
! CALL GFLCHK("STEPO End           ")

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPO_OOPS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE STEPO_OOPS
