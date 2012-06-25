SUBROUTINE ELSAC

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
!     ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NSTOP  ,LOBSC1   ,LSCREEN
USE YOMLUN   , ONLY : NULOUT   ,NEFLS    ,NEFLSS
USE YOMINI   , ONLY : NEINI    ,LBIAS
USE ELBC0A_MOD,ONLY : LQCPL    ,LEREADINI
USE ELBC0B_MOD,ONLY : LECOBI
USE ELBC3_MOD, ONLY : LESWLS   ,NDD01
USE YEMCT0   , ONLY : LSMIXBC, ERESBC, VEXPLSMIX
USE YOMDIM   , ONLY : NFLEVG, NFLSUR, NSPEC2, NS3D, NS2D, NFLEVL, NSMAX, NMSMAX
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA3, SPA2, SPA1
USE YOMGEM   , ONLY : YRVETA
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YEMGEO   , ONLY : EDELX, EDELY
USE YOMSP_PTRS, ONLY : MSPTR_SP

!     ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IECLS, IEFLS, IFIC, ISTEP, JFIC
INTEGER(KIND=JPIM) :: IM, IN, ISP, IPAR, JLEV, INMAX, IKLS, IKHR, IKSTAR
REAL(KIND=JPRB) :: ZWVER, ZWHOR, ZWWRK, ZWTOT

LOGICAL :: LLCOPY_3_TO_7, LLEDF, LLENMI, LLFIRST, LLINIT, LLREAD_INITIAL_DATA
LOGICAL :: LLMIXPS

REAL(KIND=JPRB),ALLOCATABLE :: ZSPA3BC(:,:,:),ZSPA2BC(:,:),ZSPA1BC(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

#include "dfi.intfb.h"
#include "elsirf.intfb.h"
#include "elswa3.intfb.h"
#include "sp3to7.intfb.h"
#include "sp7to3.intfb.h"
#include "upspec.intfb.h"

!     ----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSAC',0,ZHOOK_HANDLE)
!     ----------------------------------------------------------------------
!*    1. Save coupling values needed for classical temporal loop
!    -------------------------------------------------------

IF (LECOBI) THEN
  IEFLS=NEFLSS
ENDIF

LLCOPY_3_TO_7=.FALSE.
IF ((NCONF == 501).AND.(.NOT.LEREADINI)) THEN
  CALL SP3TO7
  LLCOPY_3_TO_7=.TRUE.
ENDIF

!----------------------------------------------------------------------
!*    2. Compute the number of initial and boundary data files
!        and initialize some logicals
!    -----------------------------------------------------

ISTEP=1

IF (LECOBI.AND..NOT.LFPART2.AND.(NSTOP /= 0.OR.NEINI /= 0) ) THEN
  !ms  if LBIAS I have to read LBC for date & date-6h (for this in loop JFIC=0)
  IF ( LBIAS ) THEN
    IFIC=0
    ISTEP=-1
  ELSE
    IFIC=2
  ENDIF
ELSEIF (LECOBI .AND. NCONF  ==  701) THEN
  IFIC=1
ELSE
  IFIC=0
ENDIF

IF (NEINI == 2) THEN
  LLEDF=.TRUE.
  LLENMI=.FALSE.
ELSE
  IF (NEINI == 1) THEN
    LLEDF=.FALSE.
    LLENMI=.TRUE.
  ELSE
    LLEDF=.FALSE.
    LLENMI=.FALSE.
  ENDIF
ENDIF

WRITE(UNIT=NULOUT,FMT='(''NMI on INITIAL FIELDS : '',L3)')LLENMI
WRITE(UNIT=NULOUT,FMT='(''D.F. on INITIAL FIELDS : '',L3)')LLEDF

!----------------------------------------------------------------------
!*    3. Loop on the boundary data files: Read/Write.
!    ------------------------------------------------

LLFIRST=.FALSE.
NDD01=0

DO JFIC=1,IFIC,ISTEP

  CALL ELSIRF(JFIC,LLFIRST)

  IF (JFIC == 1) THEN
    LESWLS=.TRUE.
  ELSE
    LESWLS=.FALSE.
  ENDIF
  IECLS=NEFLS+JFIC-1

!*  ndd01 indicates the part of gt3buf, where 0 and T lbc will be written
  IF (LQCPL.AND.(IFIC == 2)) THEN
    NDD01=JFIC
  ENDIF
  CALL ELSWA3
  NDD01=0

ENDDO


IF( LSMIXBC ) THEN
  LLMIXPS = VEXPLSMIX < 0.05_JPRB .OR. VEXPLSMIX > 8.001_JPRB
! Save spectral arrays before reading of initial state
  ALLOCATE(ZSPA3BC(NFLSUR,NSPEC2,NS3D))
  IF (LLMIXPS) ALLOCATE(ZSPA2BC(NSPEC2,NS2D))
  ALLOCATE(ZSPA1BC(NFLEVL,2))
  ZSPA3BC = SPA3
  IF (LLMIXPS) ZSPA2BC = SPA2
  ZSPA1BC = SPA1
ENDIF
!----------------------------------------------------------------------
!*    4. Initial state :
!    -------------------

LLFIRST=.TRUE.
LLREAD_INITIAL_DATA=(NCONF /= 501).OR.LEREADINI

! * read initial conditions:
IF (LLREAD_INITIAL_DATA) THEN
  CALL ELSIRF(1,LLFIRST)
  IF (NCONF == 501) LEREADINI=.FALSE.
ENDIF
IF (.NOT.LFPART2 .AND. LOBSC1 .AND. .NOT. LSCREEN) CALL UPSPEC

!*        4.1 Blending initial state with waves from ALBC000 file
!             This can only happen for conf 701 = Canari
!             ---------------------------------------------------

IF( LSMIXBC ) THEN
  INMAX = NINT(SQRT(REAL(NSMAX,JPRB)*REAL(NMSMAX,JPRB)))
  ZWWRK = SQRT(EDELX*EDELY)/(ERESBC*111111.1_JPRB)
  IKLS = NINT(0.9_JPRB*REAL(INMAX,JPRB)*ZWWRK)
  IKHR = NINT(1.1_JPRB*REAL(INMAX,JPRB)*ZWWRK)
  WRITE(NULOUT,*) 'MIXING LARGE SCALES FROM ALBC000 INTO INIT'
  WRITE(NULOUT,*) 'TOTAL (1D) WAVES:', INMAX
  WRITE(NULOUT,*) 'WAVES FROM ALBC000, 0 TO:', IKLS
  WRITE(NULOUT,*) 'WAVES FROM INIT FILE, FROM:', IKHR
  WRITE(NULOUT,*) 'MIX OF SURFACE PRESSURE:', LLMIXPS
  WRITE(NULOUT,*) 'LEVEL     WEIGHT OF ALBC WAVE 0'
  DO JLEV=1,NFLEVL
    IF ( LLMIXPS ) THEN
      ZWVER = 1.0_JPRB
    ELSE
      ZWVER = 1.0_JPRB - YRVETA%VETAH(JLEV)**VEXPLSMIX
    ENDIF
    WRITE(NULOUT,*) JLEV, ZWVER
    DO ISP=1,NSPEC2
      IM = MVALUE(ISP)
      IN = NVALUE(ISP)
      ZWWRK = SQRT( (REAL(IN,JPRB)/REAL(NSMAX,JPRB))**2 + &
 &                  (REAL(IM,JPRB)/REAL(NMSMAX,JPRB))**2 )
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
      DO IPAR=1,NS3D
	SPA3(JLEV,ISP,IPAR) = ZWTOT*ZSPA3BC(JLEV,ISP,IPAR) + &
 &                 (1.0_JPRB-ZWTOT)*SPA3(JLEV,ISP,IPAR)
      ENDDO
    ENDDO
! Mean wind
    DO IPAR=1,2
      SPA1(JLEV,IPAR) = ZWVER*ZSPA1BC(JLEV,IPAR) + &
 &           (1.0_JPRB-ZWVER)*SPA1(JLEV,IPAR)
    ENDDO
  ENDDO
! Surface pressure
  IF( LLMIXPS ) THEN
    DO ISP=1,NSPEC2
      IM = MVALUE(ISP)
      IN = NVALUE(ISP)
      ZWWRK = SQRT( (REAL(IN,JPRB)/REAL(NSMAX,JPRB))**2 + &
 &                  (REAL(IM,JPRB)/REAL(NMSMAX,JPRB))**2 )
      IKSTAR = NINT(REAL(INMAX,JPRB)*ZWWRK)
      IF (IKSTAR <= IKLS) THEN
        ZWTOT = 1.0_JPRB
      ELSEIF (IKSTAR >= IKHR) THEN
        ZWTOT = 0.0_JPRB
      ELSE
        ZWTOT = REAL(IKHR-IKSTAR,JPRB)/REAL(IKHR-IKLS,JPRB)
      ENDIF
      IF (NPSP == 1) THEN
        SPA2(ISP,MSPTR_SP) = ZWTOT*ZSPA2BC(ISP,MSPTR_SP) + &
 &                (1.0_JPRB-ZWTOT)*SPA2(ISP,MSPTR_SP)
      ENDIF
    ENDDO
  ENDIF
ENDIF


!*         4.2 Initialisation of initial conditions:
LLINIT=((LLEDF).OR.(LLENMI).AND..NOT.LFPART2)
IF (LLINIT) THEN
  ! Normal Mode Initialization call
  IF (LLENMI) WRITE(UNIT=NULOUT,FMT='(A)') 'NMI NOT YET IMPLENTED'
  ! Digital filters initialization call
  IF (LLEDF) CALL DFI
ENDIF

!----------------------------------------------------------------------
!*    5. Restore coupling values needed for classical temporal loop
!    -----------------------------------------------------------

IF ((NCONF == 501).AND.LLCOPY_3_TO_7) THEN
  CALL SP7TO3
ENDIF

!     ----------------------------------------------------------------------

IF( LSMIXBC ) THEN
  DEALLOCATE(ZSPA3BC)
  IF( LLMIXPS ) DEALLOCATE(ZSPA2BC)
  DEALLOCATE(ZSPA1BC)
ENDIF

IF (LHOOK) CALL DR_HOOK('ELSAC',1,ZHOOK_HANDLE)
END SUBROUTINE ELSAC
