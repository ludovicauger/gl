SUBROUTINE SUMCC(KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOEPHY   , ONLY : LECURR   ,LE4ALB
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMMCC   , ONLY : N923     ,NCLIMTOT ,NCLIMR   ,NCLIGC   ,&
 & NDIFC    ,NJDCR    ,NP1      ,NP2      ,CLIMR    ,&
 & NOACOMM  ,LMCC01   ,LMCC02   ,LMCC03   ,LMCC04   ,&
 & LMCCEC   ,LMCCIEC  ,LMCC12   ,LMCC19   ,LN923    ,LMCCICEIC,&
 & LMCC05   ,NFRCPL
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,NFRCO     ,NPRINTLEV,LALLOPR
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : TSTEP
USE YOMGEM   , ONLY : NGPTOT

USE YOMMP    , ONLY : MYPROC
USE YOMCOM  , ONLY :  SSTMSK   ,OMLDTH   ,GTTLIN   ,SSTPRE

!**** *SUMCC* * - ROUTINE TO INITIALIZE SWITCHES FOR THE CLIMATE VERSION

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMMCC

!**   INTERFACE.
!     ----------
!        *CALL* *SUMCC(KULOUT)*

!     EXPLICIT ARGUMENTS :  KULOUT
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMMCC

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        Michel Deque *CNRM*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-09-15
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by M. Deque     : 94-08-29 adds LMCC19 for aerosols
!        Modified by M. Deque     : 95-01-02 adds LMCC20 for soil moisture
!        Modified by M.Hamrud     : 95-02-14 removed read of namdyn,
!                                   routine now called after SUDYN
!        Modified by T. Stockdale : 95-08-24 adds LMCC04 for IFS coupling
!        Modified by D. Giard     : 97-03-13 New 923 -> LN923, N923; LMCC13M
!        Modified by P. Viterbo   : 97-10-07 New version of upcliedm
!                                       NCLIM,NCLIGC,NDIFC,NJDCR,NP1,NP2
!                                       and allocate of array CLIMR
!        Modified by T. Stockdale : 98-07-16 New updcliedm for OASIS coupling
!        Modified by S. Kertesz   : 99-12-16 N923=7 allowed
!        Modified by D. Giard     : 00-09-12 cleaning of old 923
!        Modified by M.Hamrud     : 04-10-01 CY28 Cleaning
!        Modified by D. Giard     : 04-09-15 new 923 configurations allowed
!        Modified by A.Alias      : GMEGEC/EAC list of modifications
!                    JPh. Piedelievre : coupled model in distributed memory mode.
!                                       coupled model in UPDCPL mode (LMCC05,NFRCPL)
!        JJMorcrette, 20060605 MODIS albedo

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM)               :: IOPROC, ISTEP, ITIM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL    :: LLP

#include "inicou.intfb.h"
#include "posnam.intfb.h"
#include "sucom.intfb.h"

#include "nammcc.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

!        1.1 Set implicit default values

IF (LHOOK) CALL DR_HOOK('SUMCC',0,ZHOOK_HANDLE)
LMCC01 = .FALSE.
LMCC02 = .FALSE.
LMCC03 = .FALSE.
LMCC04 = .FALSE.
LMCC05 = .FALSE.
LMCC12 = .FALSE.
LMCC19 = .FALSE.
LMCCEC = .FALSE.
LMCCIEC= .TRUE.
LMCCICEIC = .FALSE.
LN923  = .FALSE.
N923 = 0
NCLIGC=-999
NOACOMM=2
NFRCPL=999999

!     1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
ELSE
  IF (NCONF == 923) LN923 = .TRUE.
ENDIF

!      ----------------------------------------------------------------

!*       2.    MODIFIES DEFAULT VALUES.
!              ------------------------

CALL POSNAM(NULNAM,'NAMMCC')
READ(NULNAM,NAMMCC)

N923 = MAX(0,MIN(11,N923))
IF (N923  ==  0) LN923 = .FALSE.
IF (LN923) THEN
  LMCC12 = .FALSE.
  LMCC19 = .FALSE.
ENDIF
IF (NFRCPL <= 0) THEN
  NFRCPL=NSTOP+1
  WRITE(KULOUT,*) ' IN SUMCC, NFRCPL REPLACED BY : ',NFRCPL
ENDIF
LLP = NPRINTLEV >= 1.OR. LALLOPR
IF(LMCC05.AND.NFRCPL <= NSTOP) THEN
  ALLOCATE(OMLDTH(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'OMLDTH    ',SIZE(OMLDTH),SHAPE(OMLDTH)
  ALLOCATE(GTTLIN(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'GTTLIN    ',SIZE(GTTLIN),SHAPE(GTTLIN)
  ALLOCATE(SSTPRE(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'SSTPRE    ',SIZE(SSTPRE),SHAPE(SSTPRE)
  ALLOCATE(SSTMSK(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'SSTMSK    ',SIZE(SSTMSK),SHAPE(SSTMSK)
ENDIF
! To initialize the YOMCOM common used by the COM coupling.

IF (LMCCEC) THEN
  NFRCPL=NFRCO
  IF (LMCC04) THEN
    NCLIMTOT=3
    NCLIMR=1
    NCLIGC(1)=174
    NCLIGC(2)=139
    NCLIGC(3)=31
    IF (LECURR .AND. .NOT.LE4ALB) THEN
      NCLIMTOT=5
      NCLIGC(4)=131
      NCLIGC(5)=132
    ELSEIF (LE4ALB .AND. .NOT.LECURR) THEN
      NCLIMTOT=7
      NCLIGC(4)=15
      NCLIGC(5)=16
      NCLIGC(6)=17
      NCLIGC(7)=18
    ELSEIF (LE4ALB .AND. LECURR) THEN
      NCLIMTOT=9
      NCLIGC(4)=131
      NCLIGC(5)=132
      NCLIGC(6)=15
      NCLIGC(7)=16
      NCLIGC(8)=17
      NCLIGC(9)=18
    ENDIF
  ELSE
    NCLIMR=3
    NCLIMTOT=NCLIMR
    NCLIGC(1)=31
    NCLIGC(2)=139
    NCLIGC(3)=174
  ENDIF
  IF (LMCCIEC) THEN
    NP1=1
    NP2=2
    ITIM=2
  ELSE
    NP1=1
    NP2=NP1
    ITIM=1
  ENDIF
  IF(NCLIMR == 0) THEN
    NDIFC=-999
    NJDCR=-999
  ENDIF

! Allocates the necessary space

  ALLOCATE(CLIMR(NGPTOT,ITIM,NCLIMTOT))
  IF(NPRINTLEV >= 1.OR. LALLOPR)&
   & WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)")&
   & 'CLIMR     ',SIZE(CLIMR   ),SHAPE(CLIMR    )  
ENDIF

CALL SUCOM (KULOUT)

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!      -----------------------------------------------------------

!*       3.    PRINTS FINAL VALUES.
!              --------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMMCC '')')
WRITE(UNIT=KULOUT,FMT='(&
 & '' LMCC01 = '',L2,'' LMCC02 = '',L2,'' LMCC03 = '',L2, &
 & '' LMCC04 = '',L2,'' LMCCEC = '',L2,'' LMCCIEC= '',L2/ &
 & '' LMCCICEIC= '',L2,'' LMCC12 = '',L2,'' LMCC19 = '',L2/ &
 & '' LN923 = '',L2,'' N923 ='',I2,'' LMCC05 = '',L2, &
 & '' NFRCPL = '',I6)')&
 & LMCC01,LMCC02,LMCC03,LMCC04,LMCCEC,LMCCIEC,LMCCICEIC, &
 & LMCC12,LMCC19,LN923,N923,LMCC05, NFRCPL 
!      ----------------------------------------------------------------

!*       4.    PREPARES SIGNAL FOR OCEAN COUPLER.
!              ----------------------------------

! With OASIS, IOPROC must be 1. (see wrcodm.F)
IOPROC=1

IF((LMCC03).OR.(LMCC04))THEN
  ISTEP=INT(TSTEP)
  IF (LMCC03) THEN
    IF (MYPROC == IOPROC) CALL INICOU(NSTOP,NFRCPL,ISTEP)
  ELSE
    CALL INICOU(NSTOP,NFRCPL,ISTEP)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMCC',1,ZHOOK_HANDLE)
END SUBROUTINE SUMCC
