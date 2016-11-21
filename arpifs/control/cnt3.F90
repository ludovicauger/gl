SUBROUTINE CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,YDGOM5,YDODB)

!**** *CNT3*  - Controls integration job at level 3

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CNT3

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      See includes below.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      Modified : 02-09-30 V.Guidard&C.Fischer - 3dfgat coupling switched on
!      J. Masek : 12-10-2002: Call of SUPONG moved from SUDYN.
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 02-11-12  Pruning LREFFP
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C. Fischer 04-02-26 Merge Aladin into Arpege/IFS cnt3
!      C. Fischer 04-10-20 call sueqlimsat
!      Y.Tremolet    21-Jul-2004 Model error
!      M. Jidane : 13-04-2006 : SWAP37 NO MORE IN USE
!      M. Drusch:    17-Jan-2007 introduce nconf 302
!      B. Chapnik:  22-sep-2008 allows upspec for aladin
!      G. Desroziers 22-Dec-2008: Enable transf. of ARPEGE file in GRIB format (to be used in femars)
!      K. Yessad: Sep 2010: merge CMAC and CNMI + cleanings.
!      R. El Khatib : 16-Jul-2012 Fullpos move away from STEPO
!      H. Varella: July 2012: Read in ARPEGE format and write in RAW format
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      P. Brousseau (Apr 2014) IAU
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      K. Yessad (July 2014): Move some variables.
!     F. Vana  05-Mar-2015  Support for single precision
!      B. Bochenek (Apr 2015): Phasing: update
!      A. Geer      27 Jul 2015  More OOPS cleaning: VARBC by argument
!      O. Marsden    Aug 2016  Removed use of SPA3

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, LNF, LOBSC1, LELAM, LECMWF
USE YOMMP0   , ONLY : NPROC
USE YEMCT0   , ONLY : LEQLIMSAT
USE YOMCT3   , ONLY : NSTEP
USE YOMIAU   , ONLY : LIAU
USE YOMINI   , ONLY : LDFI
USE YOMTIM   , ONLY : RSTART, RVSTART, RTIMEF
USE YOMVAR   , ONLY : LTEST, LINITCV, LFEMARSF, LFEMARSF_RAW, LFEMARSD,&
                    & LFEMARSD_WRITERAW
USE YOEPHY   , ONLY : YREPHY
USE YOERAD   , ONLY : YRERAD
USE YOMPHY   , ONLY : YRPHY
USE YOMRIP0  , ONLY : NINDAT   ,NSSSSS
USE YOMRIP   , ONLY : YRRIP
USE STOPH_MIX, ONLY : YRSTOPH
USE YOMMCC   , ONLY : YRMCC
USE GFL_SUBS_MOD, ONLY : DEACT_CLOUD_GFL, REACT_CLOUD_GFL
USE YOM_YGFL , ONLY : YGFL
USE YOMLCZ   , ONLY : GPFORCEU, GPFORCEV, GPFORCET, GPFORCEQ, GPFORCESP
USE SPECTRAL_FIELDS_MOD
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD, ONLY : DBASE

!      -----------------------------------------------------------

IMPLICIT NONE


TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to RERESF
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
TYPE(CLASS_SUPERGOM), INTENT(INOUT), OPTIONAL :: YDGOM5
CLASS(DBASE)     ,INTENT(INOUT), OPTIONAL :: YDODB

REAL(KIND=JPRD) :: ZCT, ZVT, ZWT
TYPE(SPECTRAL_FIELD) :: ZSPA
REAL(KIND=JPRB), ALLOCATABLE :: ZSPQ1(:,:),ZSPQ2(:,:), ZSPQ(:,:)

INTEGER(KIND=JPIM) :: JLEV

CHARACTER (LEN = 9) ::  CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "user_clock.h"

#include "edir_trans.h"
#include "cnt4.intfb.h"
#include "pertsekf_v2.intfb.h"
#include "csta.intfb.h"
#include "dfi.intfb.h"
#include "elsac.intfb.h"
#include "opdis.intfb.h"
#include "reresf.intfb.h"
#include "spnorm.intfb.h"
#include "su3yom.intfb.h"
#include "sueqlimsat.intfb.h"
#include "suforce.intfb.h"
#include "suiauinif.intfb.h"
#include "supong.intfb.h"
#include "swap73.intfb.h"
#include "updo3ch.intfb.h"
#include "updrgas.intfb.h"
#include "upspec.intfb.h"
#include "grbspa.intfb.h"
#include "grbspa_mf.intfb.h"
#include "suinif.intfb.h"
#include "ininemo.intfb.h"
#include "writetmp.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNT3',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE)

ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, NPROMA=>YDDIM%NPROMA, &
 & NSMAX=>YDDIM%NSMAX, NBSETLEV=>YDMP%NBSETLEV, &
 & YQ=>YGFL%YQ, GFL=>YDGFL%GFL, NRESOL=>YDDIM%NRESOL, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLEVG=>YDDIMV%NFLEVG, &
 & LREASUR=>YRPHY%LREASUR, &
 & LEO3CH=>YREPHY%LEO3CH, LEPCLD=>YREPHY%LEPCLD, &
 & LEPHYS=>YREPHY%LEPHYS, &
 & LECO2VAR=>YRERAD%LECO2VAR, LHGHG=>YRERAD%LHGHG, &
 & LNEMOCOUP=>YRMCC%LNEMOCOUP, &
 & NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP, &
 & LFORCENL=>YRSTOPH%LFORCENL)
!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS.
!              ---------------------------

WRITE(UNIT=NULOUT,FMT='('' START CNT3'')')
CALL SU3YOM
IF (LEPHYS) THEN
  IF (LEPCLD) THEN
    CALL REACT_CLOUD_GFL(YDDIMV)
  ELSE
    CALL DEACT_CLOUD_GFL(YDDIMV)
  ENDIF
ENDIF

!      -----------------------------------------------------------

!*       2.    RESTART.
!              --------

IF(NCONF == 1.OR.NCONF == 302) THEN
!  ** OPDIS IS CALLED HERE ONLY TO AVOID MEMORY FRAGMENTAION **
  CLCONF='000000000'
  CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
  ZCT=ZCT-RSTART
  ZVT=ZVT-RVSTART
  ZWT=ZWT-RTIMEF
  CALL OPDIS(CLCONF,'CNT3    ',ZCT,ZVT,ZWT,RSTART,RTIMEF)
ENDIF

!      -----------------------------------------------------------

!*       3.    TASKS BEFORE INTEGRATION
!              -------------------------

IF (.NOT.LELAM) THEN

  !*     3.1   Spherical geometry

  ! * restart and some other operations:
  IF (NCONF == 1.OR.NCONF == 302) THEN
    CALL RERESF(YDGEOMETRY,YDFIELDS)
    ! SETUP OZONE CHEMISTRY IN CASE OF RESTART
    IF(.NOT.LNF.AND.LEO3CH) THEN
      CALL UPDO3CH(YDGEOMETRY)
    ENDIF
    IF(.NOT.LNF.AND.(LECO2VAR.OR.LHGHG)) THEN
      CALL UPDRGAS
    ENDIF
  ELSE
    LNF=.TRUE.
  ENDIF

  ! * start:
  IF (LNF) THEN
    IF (LFORCENL) THEN
      CALL SUFORCE(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    ELSE
!      IF(ALLOCATED(GPFORCEU)) DEALLOCATE(GPFORCEU)
!      IF(ALLOCATED(GPFORCEV)) DEALLOCATE(GPFORCEV)
!      IF(ALLOCATED(GPFORCET)) DEALLOCATE(GPFORCET)
!      IF(ALLOCATED(GPFORCEQ)) DEALLOCATE(GPFORCEQ)
      IF(ALLOCATED(GPFORCESP)) DEALLOCATE(GPFORCESP)
      ALLOCATE(GPFORCEU(1,1,1,NSTART:1))
      ALLOCATE(GPFORCEV(1,1,1,NSTART:1))
      ALLOCATE(GPFORCET(1,1,1,NSTART:1))
      ALLOCATE(GPFORCEQ(1,1,1,NSTART:1))
      ALLOCATE(GPFORCESP(1,1,NSTART:1))
    ENDIF
    CALL CSTA(YDGEOMETRY,YDFIELDS,YDMTRAJ%YRGFL5)
  ENDIF

  ! * perturb initial conditions for the SEKF run:
  IF (NCONF == 302) THEN
    CALL PERTSEKF_V2(YDGEOMETRY,YDFIELDS%YRSURF)
  ENDIF

  ! * OASIS3 check:
#ifdef WITH_OASIS
  CALL SETOASIS3
#endif

  !* NEMO initialization.
  IF (LNEMOCOUP) CALL ININEMO(YDGEOMETRY,YDFIELDS%YRSURF)

  ! * update spectral array:
  IF (LOBSC1.AND.LINITCV) CALL UPSPEC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)


  ! * Jc computation: all computation in CNT3AD.

  IF(LNF) CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3

  ! * Jg computation: all computation in CNT3AD.

  ! * digital filter initialisation:
  IF (LNF.AND.LDFI) CALL DFI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)


ELSE

  !*     3.2   LAM geometry

  ! * LAM IAU initialization  
  IF (LIAU) THEN
    CALL SUIAUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5, YDFIELDS%YRSPEC)
  ENDIF

  ! * LAM initial state:
  IF (NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 801.OR.&
     & NCONF == 302.OR.NCONF == 501.OR.NCONF == 401.OR.((&
     & NCONF/100==1).AND.(NSTOP>0)).OR.&
     & NCONF == 601) THEN  
    IF(LTEST.AND.NCONF == 801) CALL SWAP73(YDGEOMETRY)
    CALL ELSAC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    IF(LTEST.AND.NCONF == 801) CALL SWAP73(YDGEOMETRY)
  ENDIF

  IF (LEQLIMSAT) CALL SUEQLIMSAT(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5)

  ! * sponge setup:
  IF ( NFLEVG > 1 ) THEN
    CALL SUPONG(YDGEOMETRY)
  ENDIF

ENDIF

!      -----------------------------------------------------------

!*       4. Read in ARPEGE format and write in GRIB/RAW format
!           ----------------------------------------------

IF (LFEMARSF.OR.LFEMARSD) THEN
  IF (NPROC /= 1) THEN
    WRITE (NULOUT,*)'CNT3: must run conf CNT3 with LFEMARSF or LFEMARSD with one proc only !'
    CALL ABOR1('CNT3: ABOR1 CALLED')
  ENDIF
!
! Read first file
! Note that SPA3,SPA2 seem to be already initialized somewhere before (via ICMSHFCSTINIT)
! so that "CALL SUINIF(6)" could be avoided in a future version
  LREASUR=.FALSE.
  CALL SUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,6,YDFIELDS%YRSPEC) !! was SPA3
!
  ALLOCATE (ZSPQ(NFLEVL,NSPEC2))
!*  Transform grid point to spectral

  IF (YQ%LGP) THEN
    ALLOCATE (ZSPQ1(NFLEVL,NSPEC2))
    CALL EDIR_TRANS(PSPSCALAR=ZSPQ1,&
      & KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=NBSETLEV,PGP=GFL(:,:,YQ%MP,:))
  ENDIF

  IF (LFEMARSD) THEN
    CALL ALLOCATE_SPEC(ZSPA, YDFIELDS%YRSPEC)  !! was SPA3
    ZSPA = YDFIELDS%YRSPEC  !! was SPA3
    ! Read second file and make the difference
    CALL SUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,7,YDFIELDS%YRSPEC)  !! was SPA3
    CALL SELF_SUB(YDFIELDS%YRSPEC, ZSPA)  !! was SPA3
    CALL DEALLOCATE_SPEC(ZSPA)

!*  Transform grid point to spectral

    IF (YQ%LGP) THEN
      ALLOCATE (ZSPQ2(NFLEVL,NSPEC2))
      CALL EDIR_TRANS(PSPSCALAR=ZSPQ2,&
        & KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=NBSETLEV,PGP=GFL(:,:,YQ%MP,:))
    ENDIF

  ENDIF
  WRITE(NULOUT,*) 'norms of increments at date ',NINDAT
  NSTEP = 0
  CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3

  IF (YQ%LGP) THEN
    IF ( LFEMARSD ) THEN
      ZSPQ(:,:)=ZSPQ2(:,:)-ZSPQ1(:,:)
    ELSE
      ZSPQ(:,:)=ZSPQ1(:,:)
    ENDIF
    DEALLOCATE(ZSPQ1,ZSPQ2)
  ELSE
    ZSPQ(:,:)=YDFIELDS%YRSPEC%Q(:,:) !! was SPA3
  ENDIF

  ! Write in GRIB format
IF(LECMWF)THEN
  CALL GRBSPA(YDDIM,NFLEVL,NSMAX,NSPEC2,&
            & YDFIELDS%YRSPEC%VOR,YDFIELDS%YRSPEC%DIV,YDFIELDS%YRSPEC%T, &
            & YDFIELDS%YRSPEC%Q,YDFIELDS%YRSPEC%SP,YDFIELDS%YRSPEC%OROG) !! were all SPA3
ELSE
  CALL GRBSPA_MF(NFLEVL,NSMAX,NSPEC2,YDVAB%VAH,YDVAB%VBH,&
               & YDFIELDS%YRSPEC%VOR,YDFIELDS%YRSPEC%DIV,YDFIELDS%YRSPEC%T,ZSPQ,YDFIELDS%YRSPEC%SP,YDFIELDS%YRSPEC%OROG,&
               & NINDAT,NSSSSS)  !! were all SPA3
  IF ( LFEMARSD .AND. LFEMARSD_WRITERAW ) THEN

    ! Write the differences in a raw binary format
    OPEN(UNIT=95,FORM='UNFORMATTED')

    DO JLEV=1,NFLEVL
      WRITE(95) YDFIELDS%YRSPEC%VOR(JLEV,1:NSPEC2)  !! was SPA3
      WRITE(95) YDFIELDS%YRSPEC%DIV(JLEV,1:NSPEC2)
      WRITE(95) YDFIELDS%YRSPEC%T(JLEV,1:NSPEC2)
      WRITE(95) ZSPQ(JLEV,1:NSPEC2)
    ENDDO

    WRITE(95) YDFIELDS%YRSPEC%SP(1:NSPEC2)
    WRITE(95) YDFIELDS%YRSPEC%UB(1:NFLEVL)
    WRITE(95) YDFIELDS%YRSPEC%VB(1:NFLEVL)
    CLOSE(95)

  ENDIF

  DEALLOCATE (ZSPQ)
  
ENDIF

  IF (LFEMARSF_RAW) THEN
    CALL WRITETMP(YDGEOMETRY,0,YDFIELDS%YRSPEC)  !! was SPA3
  ENDIF

ENDIF

!      -----------------------------------------------------------

!*       5.    INTEGRATION.
!              ------------

IF (.NOT.(LFEMARSF.OR.LFEMARSD)) THEN
  CALL CNT4(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,YDGOM5,YDODB)
ENDIF

WRITE(UNIT=NULOUT,FMT='('' END CNT3'')')

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CNT3',1,ZHOOK_HANDLE)
END SUBROUTINE CNT3
