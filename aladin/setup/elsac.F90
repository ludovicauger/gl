SUBROUTINE ELSAC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *ELSAC* - LAM Initialization
!     Purpose :  Read initial and lateral boundary data
!     -------    to start the integration. Write LBC to the GT3BUF
!                and optionally launch DFI or NNMI on initial data.

!** Interface :
!   ----------
!              *CALL* *ELSAC
!              Explicit arguments :  None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------

!     Externals.
!     ---------

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!      V. Ducrocq    *CNRM/GMAP*  METEO-FRANCE
!      Original : 92-06-25

!     Modifications.
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      K. Yessad (Oct 2011): in-line former ELSIN + cleanings.
!      A. Bogatchev 11-04-2014 phasing cy40, coherence with modidied modules
!                              and renamed namelists and functions
!      B. Bochenek (Oct 2013): cubic interpolation - read 3 LBC
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,LSCREEN
USE YOMLUN   , ONLY : NULOUT  
USE YOMINI   , ONLY : LDFI     ,LBIAS
USE YOMDIMF  , ONLY : YRDIMF
USE ELBC0A_MOD,ONLY : LQCPL    ,LCCPL    ,LEREADINI, LRFIRST
USE ELBC0B_MOD,ONLY : YRELBC0B
USE YEMCT0   , ONLY : LSMIXBC, ERESBC, VEXPLSMIX
USE YOMVERT  , ONLY : YRVETA
USE YOMSP_PTRS, ONLY : MSPTR_SP
USE YOMRIP   , ONLY : YRRIP
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), ALLOCATE_SPEC, &
                              & DEALLOCATE_SPEC, SPECTRAL_FIELD

!     ----------------------------------------------------------------------

IMPLICIT NONE


TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
TYPE(SPECTRAL_FIELD):: ZSPA7
INTEGER(KIND=JPIM) :: IM, IN, ISP, IPAR, JLEV, INMAX, IKLS, IKHR, IKSTAR
REAL(KIND=JPRB) :: ZWVER, ZWHOR, ZWWRK, ZWTOT

LOGICAL :: LLCOPY_3_TO_7, LLREAD_INITIAL_DATA, LLMIXPS

REAL(KIND=JPRB),ALLOCATABLE :: ZSPA3BC(:,:,:),ZSPA2BC(:,:),ZSPA1BC(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

#include "dfi.intfb.h"
#include "sueinif.intfb.h"
#include "elswa3.intfb.h"
#include "upspec.intfb.h"

LOGICAL :: LLSLOW

IF (LHOOK) CALL DR_HOOK('ELSAC',0,ZHOOK_HANDLE)

LLSLOW = ((NCONF == 501).AND.(.NOT.LEREADINI)) .OR. (&
       & LOBSC1 .AND. .NOT. LSCREEN) .OR. &
       & LDFI .OR. LSMIXBC .OR. LRFIRST 

IF (LLSLOW) THEN
  CALL ELSAC_SLOW(YDFIELDS,YDMTRAJ)
ELSE
  CALL ELSAC_FAST(YDFIELDS,YDMTRAJ)
ENDIF

IF (LHOOK) CALL DR_HOOK('ELSAC',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE ELSAC_FAST(YDFIELDS,YDMTRAJ)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE ERLBC_MOD, ONLY : ERLBC_CTX, ERLBC_SAVE_CTX, ERLBC_LOAD_CTX

TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE (ERLBC_CTX) :: YLCTX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_FAST',0,ZHOOK_HANDLE)

CALL SUEINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,1,.TRUE., YDFIELDS%YRSPEC)

CALL ERLBC_SAVE_CTX(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSPEC,YLCTX)

! Avoid reading first coupling file (same as initial conditions file)

CALL ELSAC_RDBC(YDFIELDS,YDMTRAJ,.TRUE.)

CALL ERLBC_LOAD_CTX(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSPEC,YLCTX)

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_FAST',1,ZHOOK_HANDLE)

END SUBROUTINE ELSAC_FAST

SUBROUTINE ELSAC_SLOW(YDFIELDS,YDMTRAJ)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------
!*    1. Save coupling values needed for classical temporal loop
!    -------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_SLOW',0,ZHOOK_HANDLE)
!     ----------------------------------------------------------------------

LLCOPY_3_TO_7=.FALSE.
IF ((NCONF == 501).AND.(.NOT.LEREADINI)) THEN
  CALL ALLOCATE_SPEC(ZSPA7,YDFIELDS%YRSPEC)
  ZSPA7 = YDFIELDS%YRSPEC
  LLCOPY_3_TO_7=.TRUE.
ENDIF

CALL ELSAC_RDBC(YDFIELDS,YDMTRAJ,.FALSE.)

IF( LSMIXBC ) THEN
  LLMIXPS = VEXPLSMIX < 0.05_JPRB .OR. VEXPLSMIX > 8.001_JPRB
  ! Save spectral arrays before reading of initial state
  ALLOCATE(ZSPA3BC(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YRDIMF%NS3D))
  IF (LLMIXPS) ALLOCATE(ZSPA2BC(YDGEOMETRY%YRDIM%NSPEC2,YRDIMF%NS2D))
  ALLOCATE(ZSPA1BC(YDGEOMETRY%YRDIMV%NFLEVL,2))
  ZSPA3BC = YDFIELDS%YRSPEC%SP3D
  IF (LLMIXPS) ZSPA2BC = YDFIELDS%YRSPEC%SP2D
  ZSPA1BC = YDFIELDS%YRSPEC%SP1D
ENDIF

!----------------------------------------------------------------------
!*    4. Initial state :
!    -------------------

LLREAD_INITIAL_DATA=(NCONF /= 501).OR.LEREADINI

! * read initial conditions:
IF (LLREAD_INITIAL_DATA) THEN
  CALL SUEINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,1,.TRUE., YDFIELDS%YRSPEC)
  IF (NCONF == 501) LEREADINI=.FALSE.
ENDIF
IF (LOBSC1 .AND. .NOT. LSCREEN) CALL UPSPEC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!*        4.1 Blending initial state with waves from ALBC000 file
!             This can only happen for conf 701 = Canari
!             ---------------------------------------------------

IF( LSMIXBC ) THEN
  INMAX = NINT(SQRT(REAL(YDGEOMETRY%YRDIM%NSMAX,JPRB)*REAL(YDGEOMETRY%YRDIM%NMSMAX,JPRB)))
  ZWWRK = SQRT(YDGEOMETRY%YREGEO%EDELX*YDGEOMETRY%YREGEO%EDELY)/(ERESBC*111111.1_JPRB)
  IKLS = NINT(0.9_JPRB*REAL(INMAX,JPRB)*ZWWRK)
  IKHR = NINT(1.1_JPRB*REAL(INMAX,JPRB)*ZWWRK)
  WRITE(NULOUT,*) 'MIXING LARGE SCALES FROM ALBC000 INTO INIT'
  WRITE(NULOUT,*) 'TOTAL (1D) WAVES:', INMAX
  WRITE(NULOUT,*) 'WAVES FROM ALBC000, 0 TO:', IKLS
  WRITE(NULOUT,*) 'WAVES FROM INIT FILE, FROM:', IKHR
  WRITE(NULOUT,*) 'MIX OF SURFACE PRESSURE:', LLMIXPS
  WRITE(NULOUT,*) 'LEVEL     WEIGHT OF ALBC WAVE 0'
  DO JLEV=1,YDGEOMETRY%YRDIMV%NFLEVL
    IF ( LLMIXPS ) THEN
      ZWVER = 1.0_JPRB
    ELSE
      ZWVER = 1.0_JPRB - YRVETA%VETAH(JLEV)**VEXPLSMIX
    ENDIF
    WRITE(NULOUT,*) JLEV, ZWVER
    DO ISP=1,YDGEOMETRY%YRDIM%NSPEC2
      IM = YDGEOMETRY%YRELAP%MVALUE(ISP)
      IN = YDGEOMETRY%YRLAP%NVALUE(ISP)
      ZWWRK = SQRT( (REAL(IN,JPRB)/REAL(YDGEOMETRY%YRDIM%NSMAX,JPRB))**2 + (&
                  & REAL(IM,JPRB)/REAL(YDGEOMETRY%YRDIM%NMSMAX,JPRB))**2 )
      IKSTAR = NINT(REAL(INMAX,JPRB)*ZWWRK)
      IF (IKSTAR <= IKLS) THEN
        ZWHOR = 1.0_JPRB
      ELSEIF (IKSTAR >= IKHR) THEN
        ZWHOR = 0.0_JPRB
      ELSE
        ZWHOR = REAL(IKHR-IKSTAR,JPRB)/REAL(IKHR-IKLS,JPRB)
      ENDIF
      ZWTOT = ZWVER*ZWHOR
      ! Upper air fields: vor, div, T, q
      DO IPAR=1,YRDIMF%NS3D
        YDFIELDS%YRSPEC%SP3D(JLEV,ISP,IPAR) = ZWTOT*ZSPA3BC(JLEV,ISP,IPAR) + (&
         & 1.0_JPRB-ZWTOT)*YDFIELDS%YRSPEC%SP3D(JLEV,ISP,IPAR)
      ENDDO
    ENDDO
    ! Mean wind
    DO IPAR=1,2
      YDFIELDS%YRSPEC%SP1D(JLEV,IPAR) = ZWVER*ZSPA1BC(JLEV,IPAR) + (&
       & 1.0_JPRB-ZWVER)*YDFIELDS%YRSPEC%SP1D(JLEV,IPAR)
    ENDDO
  ENDDO
  ! Surface pressure
  IF( LLMIXPS ) THEN
    DO ISP=1,YDGEOMETRY%YRDIM%NSPEC2
      IM = YDGEOMETRY%YRELAP%MVALUE(ISP)
      IN = YDGEOMETRY%YRLAP%NVALUE(ISP)
      ZWWRK = SQRT( (REAL(IN,JPRB)/REAL(YDGEOMETRY%YRDIM%NSMAX,JPRB))**2 + (&
                  & REAL(IM,JPRB)/REAL(YDGEOMETRY%YRDIM%NMSMAX,JPRB))**2 )
      IKSTAR = NINT(REAL(INMAX,JPRB)*ZWWRK)
      IF (IKSTAR <= IKLS) THEN
        ZWTOT = 1.0_JPRB
      ELSEIF (IKSTAR >= IKHR) THEN
        ZWTOT = 0.0_JPRB
      ELSE
        ZWTOT = REAL(IKHR-IKSTAR,JPRB)/REAL(IKHR-IKLS,JPRB)
      ENDIF
      IF (YDGEOMETRY%YRMP%NPSP == 1) THEN
        YDFIELDS%YRSPEC%SP2D(ISP,MSPTR_SP) = ZWTOT*ZSPA2BC(ISP,MSPTR_SP) + (&
         & 1.0_JPRB-ZWTOT)*YDFIELDS%YRSPEC%SP2D(ISP,MSPTR_SP)
      ENDIF
    ENDDO
  ENDIF
  ! Deallocations:
  DEALLOCATE(ZSPA3BC)
  IF( LLMIXPS ) DEALLOCATE(ZSPA2BC)
  DEALLOCATE(ZSPA1BC)
ENDIF ! LSMIXBC

!*         4.2 Initialisation of initial conditions (DFI):

IF (LDFI) CALL DFI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!----------------------------------------------------------------------
!*    5. Restore coupling values needed for classical temporal loop
!    -----------------------------------------------------------

IF ((NCONF == 501).AND.LLCOPY_3_TO_7) THEN
  YDFIELDS%YRSPEC = ZSPA7
  CALL DEALLOCATE_SPEC(ZSPA7)
ENDIF


!     ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_SLOW',1,ZHOOK_HANDLE)

END SUBROUTINE ELSAC_SLOW

SUBROUTINE ELSAC_RDBC (YDFIELDS,YDMTRAJ,LDSKFR)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT) :: YDMTRAJ
LOGICAL, INTENT (IN) :: LDSKFR
INTEGER (KIND=JPIM) :: ISTEP, IFIC, JFIC, IDD01

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_RDBC',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------
!*    2. Compute the number of initial and boundary data files
!        and initialize some logicals
!    -----------------------------------------------------

ISTEP=1

IF (YRELBC0B%LECOBI.AND.(YRRIP%NSTOP /= 0.OR.LDFI) ) THEN
  !ms  if LBIAS I have to read LBC for date & date-6h (for this in loop JFIC=0)
  IF ( LBIAS ) THEN
    IFIC=0
    ISTEP=-1
  ELSEIF (LCCPL) THEN
    IFIC=3
  ELSE
    IFIC=2
  ENDIF
ELSEIF (YRELBC0B%LECOBI .AND. NCONF  ==  701) THEN
  IFIC=1
ELSE
  IFIC=0
ENDIF

!----------------------------------------------------------------------
!*    3. Loop on the boundary data files: Read/Write.
!    ------------------------------------------------

IDD01=0

DO JFIC=1,IFIC,ISTEP

  IF ((JFIC > 1) .OR. (.NOT. LDSKFR)) CALL SUEINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,JFIC,.FALSE.,YDFIELDS%YRSPEC)

  !*  IDD01 indicates the part of gt3buf, where 0 and T lbc will be written
  IF ((LQCPL.OR.LCCPL).AND.((IFIC == 2).OR.(IFIC == 3))) THEN
    IDD01=JFIC
  ENDIF
  CALL ELSWA3(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV,IDD01,YDFIELDS%YRSPEC)

ENDDO

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_RDBC',1,ZHOOK_HANDLE)

END SUBROUTINE ELSAC_RDBC

END SUBROUTINE ELSAC

