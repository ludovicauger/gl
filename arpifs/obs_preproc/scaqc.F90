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

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMCST   , ONLY : RPI
USE YOMMVO   , ONLY : GSCTS
USE YOMOBA   , ONLY : MAPOMM
USE YOMNMEV  , ONLY : NR1EVENT
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI     ,RADIANS
USE YOMTHLIM , ONLY : RSCATLI  ,RSCAFAC  ,NSCADIS  ,NSCAMIN  ,&
            &         RSCADIS  ,NNSCMLE  ,RNSCMLE  ,NQSCMLE  ,RQSCMLE
USE YOMDB    , ONLY : MLNKH2B  ,MOBODY   ,ROBODY   ,ROBHDR   ,MDBDEV1, &
            &         MOBHDR   ,MDBSCCNO ,MDBSCPFL ,MDBRST   ,MDBSCSAT,&
            &         MDBREV1  ,MDBVNM   ,MDBSCIRF ,MDBONM   ,MDBREV2 ,&
            &         MDB_abnob_AT_index ,MDBOCH   ,MDBVAR  ,&
            &         MDBDSTA
USE YOMCOCTP , ONLY : NSCATT   ,NSCAT1   ,NSCAT2   ,NSCAT4   ,NSCAT5
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMNMEV  , ONLY : NR2EVENT ,ND1EVENT
USE YOMCTOBS , ONLY : ECCI
USE YOESOIL  , ONLY : RCIMIN

IMPLICIT NONE

!     DUMMY SCALARS
INTEGER_M :: KLEN
CHARACTER*(*), INTENT(IN) :: CD_MODE

!     LOCAL
INTEGER_M :: J,JOBS,JBODY
INTEGER_M :: IABNOB,ICELLN,INSTA,IPOSM,ICDTYPE(KLEN),INBINS,ISUM,ISUM_TOTAL,&
           & ICDSQNO,IOTSQNO,INBODY,IAMB,IBODY,IRSTA(4)
LOGICAL :: LLREJ,LL_TYPE(KLEN)
REAL_B :: ZAVD, ZDISTF, ZRAIN, ZDIR(2), ZSPD(2),ZDIF,ZU,ZV
REAL_B, ALLOCATABLE :: ZGLNUM(:), ZGLDIS(:), ZLIMIT(:)
REAL_B :: ZLIM, ZSUM, ZCI

#include "fcobs.h"

INTERFACE GLOBAL
#include "int_global.h"
#include "real_global.h"
END INTERFACE
INTERFACE COLLECT
#include "int_collect.h"
#include "real_collect.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0.       INITIALIZE
!                 ----------
!*
!           0.2   Initialize according to CD_MODE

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

ALLOCATE(ZGLNUM(INBINS))
ALLOCATE(ZGLDIS(INBINS))
ALLOCATE(ZLIMIT(INBINS))
ZGLNUM(:) = 0
ZGLDIS(:) = 0
IF(CD_MODE == 'ERS')   ZLIMIT(:)=RSCAFAC*RSCADIS(:)
IF(CD_MODE == 'NSCAT') ZLIMIT(:)=RSCAFAC*RNSCMLE(:)
IF(CD_MODE == 'QSCAT') ZLIMIT(:)=RSCAFAC*RQSCMLE(:)

IF (KLEN == 0) GOTO 210

ICDTYPE(1:KLEN)   = IBITS( MOBHDR(1:KLEN,MDBOCH) ,NCDTBP,NCDTOC)

IF(CD_MODE == 'ERS' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT1 .OR. ICDTYPE(1:KLEN) == NSCAT2
ELSEIF(CD_MODE == 'NSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT4
ELSEIF(CD_MODE == 'QSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT5
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT5,IOTSQNO,ICDSQNO)
ENDIF
WRITE(NULOUT,'('' *** PERFORM GLOBAL '',A5,'' QUALITY CONTROL '')') CD_MODE
WRITE(NULOUT,*) ' Total and type-restricted # of DATA: ',KLEN,COUNT(LL_TYPE)
!IF(CD_MODE == 'QSCAT') WRITE(NULOUT,*) ' MLNKH2B: ', &
!    &  MLNKH2B(1:KLEN),MLNKH2B(2:(KLEN+1))-MLNKH2B(1:KLEN)

!     ------------------------------------------------------------------

!*       1.       Calculate the distance locally
!                 ------------------------------

!           1.0   Loop the observations

OBS_LOOP1: DO JOBS = 1, KLEN
  IF(.NOT.LL_TYPE(JOBS)) CYCLE OBS_LOOP1

!*          1.1   Find out observation pointers, cell number and Ts
  IABNOB = MOBHDR(JOBS,MDB_abnob_AT_index)
  IPOSM  = MAPOMM(IABNOB)
  ICELLN = MOBHDR(JOBS,MDBSCCNO)

!*          1.2   QuickScat section
  IF(CD_MODE == 'QSCAT') THEN
    INBODY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
    ZRAIN=ROBHDR(JOBS,MDBSCSAT)

!*          1.2.1 Reject QuickScat data at the swath edges
!                 This should be taken care of by BLACKLIST!
!
! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738
! x x                                                                     x x

    IF( ICELLN <= 2 .OR.  ICELLN >= 37 ) THEN
      MOBHDR(JOBS,MDBRST)  = ICHSTAT_REJECT( MOBHDR(JOBS,MDBRST))
      CALL SRGEVENT('SET E',MOBHDR(JOBS,MDBREV2),NR2EVENT(3,IOTSQNO),1)
    ENDIF

!*          1.2.2 Reject report if less than two ambiguous winds
    IF(INBODY < 4) THEN
      MOBHDR(JOBS,MDBRST)  = ICHSTAT_REJECT( MOBHDR(JOBS,MDBRST))
      MOBHDR(JOBS,MDBREV1) = ICHEV1( MOBHDR(JOBS,MDBREV1),NR1EVENT(3))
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
         &2I4,2I6,2E16.4)') JBODY,IAMB,ZU,ZV
        CALL ABOR1('ERROR IN SCATQC.  CANNOT COMPUTE QSCAT WIND DIRECTIONS.')
      ENDIF
    ENDDO BODY_LOOP1

!           1.2.4 Reject report if wind direction difference is less
!                 than +/- 135 degrees

    ZDIF = RPI - ABS(RPI - ABS(ZDIR(1) - ZDIR(2)))
    IF(ZDIF <  3._JPRB*RPI/4._JPRB) THEN
      MOBHDR(JOBS,MDBRST)  = ICHSTAT_REJECT( MOBHDR(JOBS,MDBRST))
      CALL SRGEVENT('SET E',MOBHDR(JOBS,MDBREV2),NR2EVENT(2,IOTSQNO),1)
    ENDIF

!*          1.2.5 Reject ambiguities 3 and 4, if present

!                 Until a 4-wind cost function is developed,
!                 the third and fourth ambiguities are more data
!                 than are needed by the current scat cost function.

    DO JBODY = 5, INBODY
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IBODY,MDBDSTA))
      MOBODY(IBODY,MDBDEV1) = ICHEV1( MOBODY(IBODY,MDBDEV1),ND1EVENT(19))
    ENDDO

!*          1.2.6 Reject rain contaminated QuikSCAT data

126 IF(ZRAIN /= RMDI .AND. NINT(ZRAIN) > 0) THEN
      MOBHDR(JOBS,MDBRST)  = ICHSTAT_REJECT( MOBHDR(JOBS,MDBRST))
      CALL SRGEVENT('SET E',MOBHDR(JOBS,MDBREV2),NR2EVENT(4,IOTSQNO),1)
      WRITE(NULOUT,'(''RAIN CONTAMINATED QSCAT REPORT REJECTED'')')
    ENDIF

  ELSE
!*          1.3   Select the report - Non-QuickSCAT case

    ZCI    = ECCI(IABNOB)
    IF(ZCI > RCIMIN) CYCLE OBS_LOOP1
    CALL NGERSTA(MOBHDR(JOBS,MDBRST),INSTA,IRSTA)
    IF(IRSTA(2) == 1.OR.IRSTA(3) == 1.OR.IRSTA(4) == 1) CYCLE OBS_LOOP1
  ENDIF

!*          1.4   Pick up the first residual 

  ZDISTF = ROBODY(MLNKH2B(JOBS),MDBSCIRF)
  IF(ZDISTF == RMDI) CYCLE OBS_LOOP1

!*          1.5   Add the distance

  IF(CD_MODE == 'ERS') ZDISTF = SQRT(ZDISTF)
  ZGLNUM(ICELLN) = ZGLNUM(ICELLN) + _ONE_
  ZGLDIS(ICELLN) = ZGLDIS(ICELLN) + ZDISTF

!*          1.6   Close the loop over observations

ENDDO OBS_LOOP1

!*
!     ------------------------------------------------------------------

!        2.       SUM GLOBALLY AND CHECK
!                 ----------------------

!*          2.1   SUM GLOBALLY, ACROSS PROCESSORS

210  CONTINUE
IF(LMESSP) THEN
  CALL GLOBAL('SUM',NULOUT,ZGLNUM,SIZE(ZGLNUM),-1)
  CALL GLOBAL('SUM',NULOUT,ZGLDIS,SIZE(ZGLDIS),-1)
ENDIF
ISUM_TOTAL=SUM(ZGLNUM(1:INBINS))
IF(ISUM_TOTAL == 0) GOTO 9

!*          2.2   TEST THE AVERAGE DISTANCE

WRITE(NULOUT,'('' *** GLOBAL SCATT QUALITY CONTROL         '')')
WRITE(NULOUT,'(''     CELL NO.  N.OBS.  AV.DIST.  MAX.DIST. QC.LIMIT '')')
ISUM  = 0
LLREJ = .FALSE.

DO J = 1, INBINS
  IF(CD_MODE == 'ERS' .AND. MOD(J-3,4) /= 0) CYCLE

  ZAVD = _ZERO_
  IF(ZGLNUM(J) > 0) ZAVD = ZGLDIS(J)/ZGLNUM(J)
  ISUM = ISUM + ZGLNUM(J)
  IF(ZAVD > ZLIMIT(J) .AND. ZGLNUM(J) > NSCAMIN) LLREJ=.TRUE.

  WRITE(NULOUT,'(4X,I8,1X,I7,2X,2(F8.2,3X),L2)') &
   & J,INT(ZGLNUM(J)),ZAVD,ZLIMIT(J),LLREJ
ENDDO
WRITE(NULOUT,'(''     TOTAL OF '',I10,1x,A5,1x,&
               &'' SCATT REPORTS USED IN THE Q.C. '')') ISUM,CD_MODE
!*
!           2.3   IF DISTANCE IS EXCESSIVE, THEN REJECT ALL SCATT DATA
!                 OF THIS TYPE

IF(.NOT.LLREJ) THEN
  WRITE(NULOUT,'(1x,a5,''  SCATT DATA PASSED GLOBAL CHECK '')') CD_MODE
ELSE
  WRITE(NULOUT,'(1x,a5,''  SCATT DATA FAILED GLOBAL CHECK '')') CD_MODE

  IF (KLEN > 0) THEN
    DO JOBS = 1, KLEN
      IF(LL_TYPE(JOBS)) THEN
        MOBHDR(JOBS,MDBRST)  = ICHSTAT_REJECT( MOBHDR(JOBS,MDBRST))
        MOBHDR(JOBS,MDBREV1) = ICHEV1( MOBHDR(JOBS,MDBREV1),NR1EVENT(16))
      ENDIF
    ENDDO
  ENDIF

ENDIF

!*
!           9.    FINISH
9 CONTINUE
DEALLOCATE(ZGLNUM,ZGLDIS,ZLIMIT)

RETURN
END SUBROUTINE SCAQC
