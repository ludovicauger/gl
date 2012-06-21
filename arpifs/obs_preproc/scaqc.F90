SUBROUTINE SCAQC(KLEN,CD_MODE)

!**** SUBROUTINE SCAQC - GLOBAL SCATTEROMETER QUALITY CONTROL

!          HEIKKI JARVINEN   ECMWF          15/SEP/1997
!          DRASKO VASILJEVIC ECMWF          25/OCT/1999

!*    PURPOSE
!     -------

!        CHECK THE "AVERAGE DISTANCE TO THE CONE" FOR THE SCATTEROMETER
!     DATA.

!*    INTERFACE
!     ---------

!     ***CALL SCAQC(KLEN,CD_MODE)
!     WHERE KLEN   = NUMBER OF DATA
!           CD_MODE= Modus operandii

!        SCAQC IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     2005-05 C.Payan : Use of sea-ice cc field controlled by NUSE_ECCI

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RPI
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI     ,RADIANS
USE YOMTHLIM , ONLY :   RSCAFAC  ,NSCADIS  ,NSCAMIN  ,&
 & RSCADIS  ,NNSCMLE  ,RNSCMLE  ,NQSCMLE    
USE YOMDB
USE YOMCOCTP , ONLY : NSCATT   ,NSCAT2   ,NSCAT4   ,NSCAT5
USE YOMNMEV  , ONLY : NR2EVENT ,ND1EVENT,NR1EVENT
USE YOMSCC   , ONLY : NTHINSCA
USE GOMS     , ONLY : YGOMEC   ,NUSE_ECCI
USE MPL_MODULE

IMPLICIT NONE

INTERFACE
#include "surf_inq.h"
END INTERFACE

#include "abor1.intfb.h"
#include "cmoctmap.intfb.h"
#include "ngersta.intfb.h"

!     DUMMY SCALARS
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_MODE 
INTEGER(KIND=JPIM) :: J,JOBS,JBODY,IDBREV2
INTEGER(KIND=JPIM) :: ICELLN,INSTA,IPOSM,ICDTYPE(KLEN),INBINS,ISUM,ISUM_TOTAL,&
 & ICDSQNO,IOTSQNO,INBODY,IAMB,IBODY,IRSTA(4)  
LOGICAL :: LLREJ,LL_TYPE(KLEN)
REAL(KIND=JPRB) :: ZAVD, ZDISTF, ZQSCATQC, ZDIR(2), ZSPD(2),ZDIF,ZU,ZV
INTEGER(KIND=JPIM), ALLOCATABLE :: IGLNUM(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGLDIS(:), ZLIMIT(:)
REAL(KIND=JPRB) :: ZCI,ZRCIMIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"

#include "openmp_obs.h"
!     ------------------------------------------------------------------

!*       0.       INITIALIZE
!                 ----------
!*
!           0.2   Initialize according to CD_MODE

IF (LHOOK) CALL DR_HOOK('SCAQC',0,ZHOOK_HANDLE)
CALL SURF_INQ(PRCIMIN=ZRCIMIN)
IF(CD_MODE == 'ERS' )THEN
  INBINS=NSCADIS
ELSEIF(CD_MODE == 'NSCAT' )THEN
  INBINS=NNSCMLE
ELSEIF(CD_MODE == 'QSCAT' )THEN
  INBINS=NQSCMLE
ELSE
  WRITE(NULERR,'(''BAD CD_MODE IN SCAQC '',A5)') CD_MODE
  CALL ABOR1('SCAQC: BAD CD_MODE')
ENDIF

ALLOCATE(IGLNUM(INBINS))
ALLOCATE(ZGLDIS(INBINS))
ALLOCATE(ZLIMIT(INBINS))
IGLNUM(:) = 0
ZGLDIS(:) = 0
IF(CD_MODE == 'ERS')   ZLIMIT(:)=RSCAFAC*RSCADIS(:)
IF(CD_MODE == 'NSCAT') ZLIMIT(:)=RSCAFAC*RNSCMLE(:)

IF (KLEN == 0) GOTO 210

ICDTYPE(1:KLEN)   =  ROBHDR(1:KLEN,MDB_CODETYPE_AT_HDR)

IF(CD_MODE == 'ERS' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT2
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT2,IOTSQNO,ICDSQNO)
ELSEIF(CD_MODE == 'NSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT4
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT4,IOTSQNO,ICDSQNO)
ELSEIF(CD_MODE == 'QSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT5
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT5,IOTSQNO,ICDSQNO)
ENDIF
WRITE(NULOUT,'('' *** PERFORM GLOBAL '',A5,'' QUALITY CONTROL '')') CD_MODE
WRITE(NULOUT,*) ' Total and type-restricted # of DATA: ',KLEN,COUNT(LL_TYPE)
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!*       1.       Calculate the distance locally
!                 ------------------------------

!           1.0   Loop the observations

OBS_LOOP1: DO JOBS = 1, KLEN
  IF(.NOT.LL_TYPE(JOBS)) CYCLE OBS_LOOP1

!*          1.1   Find out observation pointers, cell number and Ts
  IPOSM  = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
  ICELLN = ROBHDR(JOBS,MDBSCCNO)

!*          1.2   QuickScat section
  IF(CD_MODE == 'QSCAT') THEN
    INBODY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
    ZQSCATQC=ROBHDR(JOBS,MDBSCSAT)

!*          1.2.1 Reject QuickScat data at the swath edges
!                 This should be taken care of by BLACKLIST!

! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738
! x x x x                                                             x x x x

    IF( ICELLN <= 4 .OR.  ICELLN >= 35 ) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      IDBREV2 = ROBHDR(JOBS,MDBREV2)
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(3,IOTSQNO),1)
      ROBHDR(JOBS,MDBREV2) = IDBREV2
    ENDIF

!*          1.2.2 Reject report if less than two ambiguous winds
    IF(INBODY < 4) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT(3))
      GOTO 126
    ENDIF

!*          1.2.3 Reject QuikSCAT winds if the directions of the wind
!*                solutions are not sufficiently diverse

!           This algorithm is designed for two winds only.
!           Another QC algorithm will be needed if more than two winds are
!           assimilated.

    BODY_LOOP1: DO JBODY = 1, 4, 2
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      ZU   = ROBODY(IBODY  ,MDBVAR)
      ZV   = ROBODY(IBODY+1,MDBVAR)
      IAMB = (JBODY+1)/2
      IF(ZU /= RMDI .AND. ZV /= RMDI) THEN
        CALL UV2SD(ZU, ZV, ZSPD(IAMB), ZDIR(IAMB))
        ZDIR(IAMB) = ZDIR(IAMB)*RADIANS
      ELSE
        WRITE(NULERR,'(''  QSCATQC:: ERROR CONDITION...'')')
        WRITE(NULERR,'(''         JBODY IAMB ZU ZV ='',&
         & 2I4,2I6,2E16.4)') JBODY,IAMB,ZU,ZV  
        CALL ABOR1('ERROR IN SCATQC.  CANNOT COMPUTE QSCAT WIND DIRECTIONS.')
      ENDIF
    ENDDO BODY_LOOP1

!           1.2.4 Reject report if wind direction difference is less
!                 than +/- 135 degrees

    ZDIF = RPI - ABS(RPI - ABS(ZDIR(1) - ZDIR(2)))
    IF(ZDIF <  3._JPRB*RPI/4._JPRB) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      IDBREV2 = ROBHDR(JOBS,MDBREV2)
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(2,IOTSQNO),1)
      ROBHDR(JOBS,MDBREV2) = IDBREV2
    ENDIF

!*          1.2.5 Reject ambiguities 3 and 4, if present

!                 Until a 4-wind cost function is developed,
!                 the third and fourth ambiguities are more data
!                 than are needed by the current scat cost function.

    DO JBODY = 5, INBODY
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
      ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT(19))
    ENDDO

!*          1.2.6 Reject QuikSCAT data
!*                when more than one 25km box is rain contaminated
!*                do not discriminate on number of 25-cells that
!*                were removed due to rain contamination

    126 CONTINUE
    IF(ZQSCATQC /= RMDI .AND. IBITS(NINT(ZQSCATQC),0,3) > 1) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      IDBREV2 = ROBHDR(JOBS,MDBREV2)
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(4,IOTSQNO),1)
      ROBHDR(JOBS,MDBREV2) = IDBREV2
    ENDIF

!*          1.2.7 Possibly for future cycles (presently commented out):
!*                reject QuikSCAT data when for one or more 25-cells
!*                the distance-to-cone flag is set.

!   IF (ZQSCATQC /= RMDI .AND. IBITS(NINT(ZQSCATQC),3,3)/=0) THEN
!     ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
!     IDBREV2 = ROBHDR(JOBS,MDBREV2)
!     CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(5,IOTSQNO),1)
!     ROBHDR(JOBS,MDBREV2) = IDBREV2
!   ENDIF

!*          1.2.8 Reject QuikSCAT data
!*                when global instrument-performance flag is set

    IF (ZQSCATQC /= RMDI .AND. IBITS(NINT(ZQSCATQC),6,1)==1) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT(16))
    ENDIF

  ELSE
!*          1.3   Select the report - Non-QuickSCAT case

    IF (NUSE_ECCI == 1) THEN
       ZCI = YGOMEC(IPOSM)%ECCI
    ELSE
       ZCI = 0.0_JPRB
    ENDIF
    IF(ZCI > ZRCIMIN) CYCLE OBS_LOOP1
    CALL NGERSTA(INT(ROBHDR(JOBS,MDBRST)),INSTA,IRSTA)
    IF(IRSTA(2) == 1.OR.IRSTA(3) == 1.OR.IRSTA(4) == 1) CYCLE OBS_LOOP1
  ENDIF

  IF(CD_MODE == 'ERS') THEN
    IF(MOD(ICELLN,NTHINSCA) /= (NTHINSCA-1)) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      IDBREV2 = ROBHDR(JOBS,MDBREV2)
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(1,IOTSQNO),1)
      ROBHDR(JOBS,MDBREV2) = IDBREV2
    ENDIF
  ENDIF

!*          1.4   Pick up the first residual 

  ZDISTF = ROBODY(MLNKH2B(JOBS),MDBSCIRF)
  IF(ZDISTF == RMDI) CYCLE OBS_LOOP1

!*          1.5   Add the distance

  IF(CD_MODE == 'ERS') ZDISTF = SQRT(ZDISTF)
  IGLNUM(ICELLN) = IGLNUM(ICELLN) + 1.0_JPRB
  ZGLDIS(ICELLN) = ZGLDIS(ICELLN) + ZDISTF

!*          1.6   Close the loop over observations

ENDDO OBS_LOOP1

!*
!     ------------------------------------------------------------------

!        2.       SUM GLOBALLY AND CHECK
!                 ----------------------

!*          2.1   SUM GLOBALLY, ACROSS PROCESSORS

210  CONTINUE

IF (CD_MODE == 'ERS' .OR. CD_MODE == 'NSCAT') THEN
  CALL MPL_ALLREDUCE(IGLNUM, 'SUM',CDSTRING='SCAQC:')

  ISUM_TOTAL=SUM(IGLNUM(1:INBINS))
  IF(ISUM_TOTAL == 0) GOTO 9
  LLREJ = .FALSE.

  CALL MPL_ALLREDUCE(ZGLDIS, 'SUM', LDREPROD=.TRUE.,CDSTRING='SCAQC:')

!*          2.2   TEST THE AVERAGE DISTANCE

  WRITE(NULOUT,'('' *** GLOBAL SCATT QUALITY CONTROL         '')')
  WRITE(NULOUT,'(''     CELL NO.  N.OBS.  AV.DIST.  MAX.DIST. QC.LIMIT '')')
  ISUM  = 0

  DO J = 1, INBINS
    IF(CD_MODE == 'ERS' .AND. MOD(J-3,4) /= 0) CYCLE

    ZAVD = 0.0_JPRB
    IF(IGLNUM(J) > 0) ZAVD = ZGLDIS(J)/IGLNUM(J)
    ISUM = ISUM + IGLNUM(J)
    IF(ZAVD > ZLIMIT(J) .AND. IGLNUM(J) > NSCAMIN) LLREJ=.TRUE.

    WRITE(NULOUT,'(4X,I8,1X,I7,2X,2(F8.2,3X),L2)') &
     & J,INT(IGLNUM(J)),ZAVD,ZLIMIT(J),LLREJ  
  ENDDO
  WRITE(NULOUT,'(''     TOTAL OF '',I10,1x,A5,1x,&
   & '' SCATT REPORTS USED IN THE Q.C. '')') ISUM,CD_MODE  
!*
!             2.3   IF DISTANCE IS EXCESSIVE, THEN REJECT ALL SCATT DATA
!                   OF THIS TYPE

  IF(.NOT.LLREJ) THEN
    WRITE(NULOUT,'(1x,a5,''  SCATT DATA PASSED GLOBAL CHECK '')') CD_MODE
  ELSE
    WRITE(NULOUT,'(1x,a5,''  SCATT DATA FAILED GLOBAL CHECK '')') CD_MODE

    IF (KLEN > 0) THEN
      DO JOBS = 1, KLEN
        IF(LL_TYPE(JOBS)) THEN
          ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
          ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT(16))
        ENDIF
      ENDDO
    ENDIF

  ENDIF
ENDIF

!*
!           9.    FINISH
9 CONTINUE
DEALLOCATE(IGLNUM,ZGLDIS,ZLIMIT)

IF (LHOOK) CALL DR_HOOK('SCAQC',1,ZHOOK_HANDLE)
END SUBROUTINE SCAQC
