SUBROUTINE SUMP0(KULOUT,KULNAM)

!**** *SUMP0*   - Sets up distributed memory variables - part 0

!     Purpose.
!     --------
!       * Define basic distributed memory variables:
!         YOMMP0 variables which are in NAMPAR1
!       * Additionally, sets up the following variables of YOMIO:
!         NPPBUFLEN, NPPFILES, LPPTSF.

!**   Interface.
!     ----------
!        *CALL* *SUMP0*

!        explicit arguments :
!        --------------------

!        implicit arguments :
!        --------------------

!     method.
!     -------
!        see documentation

!     externals.
!     ----------

!     reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     author.
!     -------
!      MPP Group *ECMWF*
!      original : 95-10-01

!     modifications.
!     --------------
!      A. Bogatchev 03-04-13 : Removing protection of aladin LSPLIT 
!                              after G.R. b-level work
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      R. El Khatib  11-May-2007 LSLONDEM=.T. as default
!      Y. Seity      31-Aug-2007 LSYNC_SLCOM LSYNC_TRANS
!      K. Yessad (Jan 2010): remove useless variables.
!      P. Marguinaud 18-May-2010 Add NDISTIO 
!      P. Marguinaud 14-Jun-2010 Add a message about NDISTIO 
!      P. Marguinaud 11-Sep-2012 IO parameters initialization + cleaning
!      P. Marguinaud 10-Oct-2013 Remove various IO options
!      K. Yessad (July 2013): minor modifications in printings (printing and setup in the same routine).
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib  15-Sep-2016 Setup of NOUTTYPE
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM , JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LFDBOP, LALLOPR, LWRTCFOU, LECMWF, LELAM, LARPEGEF
USE YOMMP0   , ONLY : NPROC, LSPLIT, LSPLITOUT, NWRTOUT, NSTRIN, NSTROUT, &
 & NFLDIN, NSLPAD, NOUTTYPE, LEQ_REGIONS, NCOMBFLEN, &
 & LSYNC_SLCOM, LSYNC_TRANS, M_BARRINC_DIWRGRID, L_GATHERV_WRGP, LSLDEBUG, &
 & NDISTIO, LUSEWRGRIDALL, NPRINTLEV, NPRTRW, MYSETW, NPRTRV, MYSETV
USE YOMGRIB  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP, NGRBZ, &
 & NGRBCLWC, NGRBCIWC, NGRB118, NGRB119
USE YOMIO    , ONLY : NPPBUFLEN, NPPFILES, LPPTSF
USE YOMLUN   , ONLY : NULOUT, NULERR
USE EINT_MOD , ONLY : YRSL, YRAD
USE SPECTRAL_FIELDS_MOD, ONLY : SETUP_SPEC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULNAM 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), EXTERNAL :: IINITFDB_VPP

INTEGER(KIND=JPIM) :: ISTAT, IU
LOGICAL :: LLP
LOGICAL :: LSLONDEM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

#include "nampar1.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMP0',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     1. DEFAULT VALUES.
!     ------------------

IF(NCONF/100 == 1) THEN
  LSPLIT=.FALSE.
ELSE
  IF (LWRTCFOU) THEN
    LSPLIT=.FALSE.
  ELSE
    LSPLIT=.TRUE.
  ENDIF
ENDIF
LSLONDEM=.TRUE.
LSPLITOUT=.FALSE.
IF ( LECMWF ) THEN
  LEQ_REGIONS=.TRUE.
ELSE
  LEQ_REGIONS=.FALSE.
ENDIF
IF(LFDBOP) THEN
  NWRTOUT=1
ELSE
  NWRTOUT=NPROC
ENDIF
LPPTSF=.TRUE.
NSLPAD=0
IF (LARPEGEF) THEN
  NOUTTYPE=1
ELSE
  NOUTTYPE=-1
ENDIF
NFLDIN=0
IF ( LECMWF ) THEN
  NSTRIN=1
  NSTROUT=0
ELSE
  NSTRIN=NPROC
  NSTROUT=1
ENDIF

! set ncombflen (in words) to a value less than the mailbox size (in bytes).
NCOMBFLEN=1800000
NPPBUFLEN=100000
NPPFILES=0

LSYNC_SLCOM=.FALSE.
LSYNC_TRANS=.FALSE.
LSLDEBUG=.FALSE.

NDISTIO=0
LUSEWRGRIDALL=.FALSE.

!     ------------------------------------------------------------------

!     2. Read NAMPAR1 namelist.
!     -------------------------

CALL POSNAM(KULNAM,'NAMPAR1')
READ(KULNAM,NAMPAR1)

!     ------------------------------------------------------------------

!     3. Checkings and resettings.
!     ----------------------------

NSTRIN = MIN (NSTRIN, NPROC)
IF (NSTRIN <=0) NSTRIN = NPROC
NSTROUT = MIN (NSTROUT, NPROC)
IF (NSTROUT <=0) NSTROUT = NPROC

IF (.NOT. (NDISTIO(1) >= 0 .AND. NDISTIO(1) <=3)) THEN
  WRITE(KULOUT,*) " SUMP0: NDISTIO(1) must be either 0, 1, 2 or 3"
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SUMP0: ABOR1 CALLED')
ENDIF

WRITE(KULOUT, *) " NDISTIO(1) = ", NDISTIO(1)
IF (NDISTIO(1) == 1) THEN
  WRITE (KULOUT, '(I6," FILES WILL BE CREATED ON OUTPUT")') NSTROUT
  WRITE (KULOUT, *)
ENDIF

! * Test that LSPLIT=.F. when using option LWRTCFOU with DM.
IF (LWRTCFOU.AND.LSPLIT) THEN
  WRITE(KULOUT,'(1X,A)') ' SUMP0: when LWRTCFOU=T, LSPLIT must be equal to .FALSE. .'
  WRITE(KULOUT,'(1X,A)') '        Relaunch job with LSPLIT = .FALSE.'
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SUMP0: ABOR1 CALLED')
ENDIF

YRSL%LSLONDEM=LSLONDEM
YRAD%LSLONDEM=LSLONDEM

IF( NOUTTYPE > 0) THEN
  IF(NOUTTYPE == 2) THEN
    LFDBOP=.TRUE.
  ELSE
    LFDBOP=.FALSE.
  ENDIF
ELSE
  IF(LFDBOP) THEN
    NOUTTYPE=2
    LSPLITOUT=.TRUE.
  ELSE
    NOUTTYPE=1
  ENDIF
ENDIF
IF(.NOT.LSPLITOUT) NWRTOUT=NPROC
IF( NSLPAD < 0 ) CALL ABOR1(' SUMP0: NSLPAD must be >=0 ')

! * Initialise FDB if required
IF(NPROC > 1.AND.LFDBOP) THEN
  ISTAT=IINITFDB_VPP('fdb')
  IF(ISTAT /= 0) THEN
    WRITE(NULERR,'(A,I4)') ' SUMP0: error from IINITFDB_VPP ',ISTAT
    CALL ABOR1(' SUMP0: error from IINITFDB_VPP ')
  ENDIF
ENDIF

!  Setup distributed spectral field type

CALL SETUP_SPEC(NPRTRV, NPRTRW, MYSETV, MYSETW, LELAM, NULOUT, &
 & NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP, NGRBZ, &
 & NGRBCLWC, NGRBCIWC, NGRB118, NGRB119, -99)

!     ------------------------------------------------------------------

!     4. Printings.
!     -------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = KULOUT
WRITE(IU,*) ''
WRITE(IU,'('' ----- PRINTINGS IN SUMP0: '')')
WRITE(IU,'('' NDISTIO = '',30I2)') NDISTIO
WRITE(IU,'('' NCOMBFLEN = '',I12)') NCOMBFLEN
WRITE(IU,'('' LSYNC_SLCOM = '',L2)') LSYNC_SLCOM
WRITE(IU,'('' LSYNC_TRANS = '',L2)') LSYNC_TRANS
WRITE(IU,'('' YRSL%LSLONDEM = '',L2)')YRSL%LSLONDEM
WRITE(IU,'('' YRAD%LSLONDEM = '',L2)')YRAD%LSLONDEM
WRITE(IU,'('' NSTRIN = '',I4,'' NSTROUT = '',I4)') NSTRIN,NSTROUT  
WRITE(IU,'('' NOUTTYPE = '',I2)') NOUTTYPE
WRITE(IU,'('' NFLDIN = '',I4)') NFLDIN
WRITE(IU,'('' LSPLITOUT = '',L2)') LSPLITOUT
WRITE(IU,*) ' NWRTOUT = ',NWRTOUT
WRITE(IU,*) ' M_BARRINC_DIWRGIRD = ',M_BARRINC_DIWRGRID
WRITE(IU,'('' L_GATHERV_WRGP = '',L2)') L_GATHERV_WRGP
WRITE(IU,'('' LUSEWRGRIDALL = '',L2)') LUSEWRGRIDALL
WRITE(IU,'('' LEQ_REGIONS = '',L2)') LEQ_REGIONS
WRITE(IU,'('' LSPLIT = '',L2)') LSPLIT
WRITE(IU,'('' LSLDEBUG = '',L2)') LSLDEBUG

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMP0',1,ZHOOK_HANDLE)
END SUBROUTINE SUMP0
