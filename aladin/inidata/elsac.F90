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
!            ELSIRF    : Read  data from Aladin files
!            ELSIN     : Initialize data
!            ELSWA3    : Write lateral boundary in GT3BUF
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq    *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-06-25
!        V. Ivanovici : 92-11-13
!        R. Bubnova   : 95-02-09: Lateral boundary conditions differ
!                                 in principle from the initial ones.
!                                 Reading LBC forward (suppressed
!                                 possibility to initialize LBC).
!        modified : 96-01-08 R. El Khatib (dirty tempo trick LFPART2)
!        R.B & G.R. 96-05-06 (Reading LBC only if NSTOP gt 0 or NEINI ne 0)
!                   96-05-22 V.I & L.D  cleaning coupling
!ms                 97-05-   M.Siroka: Incremental DFI for LELAM
!                   97-05-09 D.Dvorak quadratic interpolation of LBC
!                   98-12-02 C.Fischer read initial data only if desired
!       R. El Khatib 99-04-07 ELSRWBUF => ELSWA3
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMDIM   , ONLY : LECOBI
USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NSTOP  ,LOBSC1   ,LSCREEN
USE YEMCT3   , ONLY : LESWLS
USE YOMLUN   , ONLY : NULOUT   ,NEFLS    ,NEFLSS
USE YOMINI   , ONLY : NEINI    ,LBIAS
USE YEMCT0   , ONLY : LQCPL    ,NDD01    ,LEREADINI

!     ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IECLS, IEFLS, IFIC, ISTEP, JFIC

LOGICAL :: LLCOPY_3_TO_7, LLEDF, LLENMI, LLFIRST, LLINIT, LLREAD_INITIAL_DATA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

#include "elsin.intfb.h"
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
  NEFLSS=NEFLS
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
!ms
!ms  if LBIAS I have to read LBC for date & date-6h (for this in loop JFIC=0)
!ms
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
NEFLSS=IEFLS
NDD01=0
!ms
DO JFIC=1,IFIC,ISTEP

  CALL ELSIRF(JFIC,LLFIRST)

  IF (JFIC == 1) THEN
    LESWLS=.TRUE.
  ELSE
    LESWLS=.FALSE.
  ENDIF
  IECLS=NEFLS+JFIC-1

!*  ndd01 indikates the part of gt3buf, where 0 and T lbc will bi written

  IF (LQCPL.AND.(IFIC == 2)) THEN
    NDD01=JFIC
  ENDIF
  CALL ELSWA3
  NDD01=0

ENDDO

NEFLSS=NEFLS
!----------------------------------------------------------------------
!*    4. Initial state :
!    -------------------

LLFIRST=.TRUE.
LLREAD_INITIAL_DATA=(NCONF /= 501).OR.LEREADINI

IF (LLREAD_INITIAL_DATA) THEN
  CALL ELSIRF(1,LLFIRST)
  IF (NCONF == 501) LEREADINI=.FALSE.
ENDIF
IF (.NOT.LFPART2 .AND. LOBSC1 .AND. .NOT. LSCREEN) CALL UPSPEC


!*         4.1 Initialisation of initial conditions:
!              -------------------------------------

LLINIT=((LLEDF).OR.(LLENMI).AND..NOT.LFPART2)
IF (LLINIT) THEN
  CALL ELSIN(LLENMI,LLEDF)
ENDIF
!----------------------------------------------------------------------
!*    5. Restore coupling values needed for classical temporal loop
!    -----------------------------------------------------------

IF(LECOBI) THEN
  NEFLSS=IEFLS
ENDIF

IF ((NCONF == 501).AND.LLCOPY_3_TO_7) THEN
  CALL SP7TO3
ENDIF

!     ----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSAC',1,ZHOOK_HANDLE)
END SUBROUTINE ELSAC
