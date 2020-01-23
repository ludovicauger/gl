SUBROUTINE CAREDO(YDODB)

!**** SUBROUTINE CAREDO - FIND REDUNDANT DRIBU REPORTS

!          FRANCOISE TAILLEFER   METEO-FRANCE    30/07/2009

!*    PURPOSE
!     -------
!        FIND REDUNDANT DRIBU REPORTS (SEVERAL IDENTICAL OBS IN THE SAME TIMESLOT).
!        CODE MAINLY FROM THE ROUTINE REDGL.

!**   INTERFACE
!     ---------
!        CALL CAREDO

!*    METHOD
!     ------
!        REDUNDANT REPORTS ARE SEARCHED AMONG ALL THE DRIBUs.
!        THE WORK IS DONE BY PROCESSOR 1, IT TAKES INTO MEMORY ALL
!        THE OBSERVATIONS FROM THE ODB.
!        ONLY THE REPORT CLOSEST TO THE ANALYSIS TIME IS RETAINED
!        AND THE REST ARE REDUNDANT, THEY ARE BLACKLISTED.

!*    EXTERNALS
!     ---------
!        REFTIM  - GET REFERENCE TIME

!**   MODIFICATIONS
!     -------------
!        F. Taillefer : 03/2014  add redundant NATSCD search
!        K. Yessad (July 2014): Move some variables.
!        D. Puech : 01/2019 : cleaning  and new odb calls
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB,   JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOBA   , ONLY : MNBOTPG
USE YOMCOCTP , ONLY : NDRIBU   ,NSYNOP   ,NATSCD
USE YOMDIMO  , ONLY : NOBTOTG
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANA   , ONLY : NANDAT   ,NANTIM
USE YOMANCS  , ONLY : RDEGREES
USE YOMMP0   , ONLY : NPRINTLEV, MYPROC
USE QAKEKI   , ONLY : NFLBLACK
USE QABOIT   , ONLY : MNBOBO   ,MPROBO 
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

!-----------------------------------------------------------------------

IMPLICIT NONE

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBHDR,  ROBODY
TYPE(LL)              :: WHERE_CONDS

!REAL(KIND=JPRB),ALLOCATABLE :: ZGL(:,:)

CHARACTER (LEN=8) ::  CLRFID, CLSTID
LOGICAL :: LLEXIT_INNER_LOOP

INTEGER(KIND=JPIM),ALLOCATABLE :: JSTA(:), JEND(:)

INTEGER(KIND=JPIM) :: IAN, ICU, ITOBS(2), IRET, IRETB, IVAR, &
 & IEND, INSQ, IOBDAT, IOBETM, IOBTYP, IPR1, IPR2, &
 & IRF, IRFDAT, IRFETM, IRFONM, IRFOTP, ISTA, &
 & JOBS, JREF, JSEQ, IFLG, IND, JBODY, INBOBS, INBVAR, INBTOT

INTEGER(KIND=JPIM) :: ITOBSTYP(2), ITCODTYP(2)
REAL(KIND=JPRB) :: ZTZS(2)
CHARACTER (LEN=12) ::  CLTOBTYP(2)

INTEGER(KIND=JPIM) :: IBOX, ITYPO 

REAL(KIND=JPRB) :: Z_ST, Z_ST_JOBS, ZOBLAT, ZOBLON, ZRFLAT, ZRFLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "reftim.intfb.h"

#include "qabitu.func.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAREDO',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
!        1.       INITIALIZE
!                 ----------

CALL REFTIM(NANDAT,NANTIM,IAN)
INBVAR=2
ITOBSTYP(1) = NDRIBU ; ITCODTYP(1) = -1 ;  CLTOBTYP(1)='Dribu' ; ZTZS(1) = 0.3_JPRB
ITOBSTYP(2) = NSYNOP ; ITCODTYP(2) = NATSCD ;  CLTOBTYP(2)='Synop/NATSCD' ; ZTZS(2)= 0.00001_JPRB

INBTOT = 0
DO IVAR = 1, INBVAR
  WRITE(NULOUT,'(" *** NO. OF ",a," REPORTS:",I10)') trim(CLTOBTYP(IVAR)),MNBOTPG(ITOBSTYP(IVAR))
  INBTOT = INBTOT + MNBOTPG(ITOBSTYP(IVAR))
ENDDO

WRITE(NULOUT,'(" *** TOTAL NO. OF REPORTS:",I10)') INBTOT

IF (INBTOT > 0) THEN

  DO IVAR = 1, INBVAR 

!  - 1.1 -  chargement en memoire de toutes les observations
    WRITE(NULOUT,'(/,'' CAREDO --> chargement global des observations '',a12,/)') CLTOBTYP(IVAR)
    WRITE(0,'(/,'' CAREDO --> chargement global des observations '',a12,/)') CLTOBTYP(IVAR)
    CALL WHERE_CONDS%APPEND('$obstype',  REAL(ITOBSTYP(IVAR),JPRD))
    CALL WHERE_CONDS%APPEND('$codetype', REAL(ITCODTYP(IVAR),JPRD))
    CALL WHERE_CONDS%APPEND('replicate_PE', -1._JPRD) ! global
    IRET = YDODB%SELECT('caredo_robhdr',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
    IRETB = YDODB%SELECT('caredo_robody',  ROBODY,  PARAMS_LL=WHERE_CONDS)
    CALL ROBHDR%SETUP_COL_POINTERS()
    CALL ROBODY%SETUP_COL_POINTERS()
    CALL ROBODY%SETUP_REPORT_INDICES()

    INBOBS = IRET

    IF (INBOBS > 0) THEN
      WRITE(NULOUT,'('' *** NO. OF '',a,'' :'',I10)') TRIM(CLTOBTYP(IVAR)),INBOBS   
      WRITE(0,'('' *** NO. OF '',a,'' :'',I10)') TRIM(CLTOBTYP(IVAR)),INBOBS   

!           3.2   CROSS CHECK
      IF (CLTOBTYP(IVAR) == 'Dribu') THEN ! Dribu
        IF (INBOBS /= MNBOTPG(ITOBSTYP(IVAR))) THEN
          WRITE(NULOUT,'('' *** ERROR IN CAREDO : '')')
          WRITE(NULOUT,'(''     EOIN WHELAN HAS DODGED THE ABORT!!!'')')
          WRITE(NULOUT,'(''     ISSUE WITH YDODB%SELECT(caredo_robhdr)'')')
          WRITE(NULOUT,'(''     NB-dribu = '',I10)') MNBOTPG(ITOBSTYP(IVAR))
          WRITE(NULOUT,'(''     NBOBS = '',I10)') INBOBS   
!EW DODGE ABORT WHILE I FIGURE OUT ISSUE WITH caredo_hdr YDODB%SELECT
!EW          CALL ABOR1('CAREDO : ERROR 1')
        ENDIF
      ENDIF

      ALLOCATE(JSTA(INBOBS))
      ALLOCATE(JEND(INBOBS))

      LLEXIT_INNER_LOOP = .FALSE.

!     ------------------------------------------------------------------
!        5.       INITIALISE SEARCH
!                 -----------------

      INSQ = 0
      ISTA = 1
      IEND = 1
      Z_ST = ROBHDR%HDR%STATID(1)

!           5.1   LOOP OVER THE GLOBAL DATAs ARRAY
!                 - THESE ARE SORTED WITH STATION ID IN A UNIQUE WAY

      DO JOBS = 2,INBOBS

!           5.2   SEARCH FOR A SEQUENCE OF MORE THAN 2 SAME STATION IDS
!                 AND COMPOSE THE INITIAL ENTRIES FOR DISTRIBUTION

        Z_ST_JOBS = ROBHDR%HDR%STATID(JOBS)
        IF (Z_ST_JOBS == Z_ST) THEN
          IEND = JOBS
        ELSE
          IF (IEND > ISTA) THEN
            INSQ = INSQ + 1
            JSTA(INSQ) = ISTA
            JEND(INSQ) = IEND
          ENDIF
          Z_ST = ROBHDR%HDR%STATID(JOBS)
          ISTA = JOBS
          IEND = JOBS
        ENDIF
      ENDDO
      IF (IEND > ISTA) THEN
        INSQ = INSQ + 1
        JSTA(INSQ) = ISTA
        JEND(INSQ) = IEND
      ENDIF

!-----------------------------------------------------------------------
!        6.       STUDY THE GLOBAL TIME-LOCATION ARRAY
!                 ------------------------------------

!           6.1   START THE LOOP OVER THE SEQUENCES

      SEQUENCE_LOOP: DO JSEQ = 1,INSQ

!           6.2   START THE OUTER LOOP

        OUTER_LOOP: DO JREF = JSTA(JSEQ),JEND(JSEQ)-1
          ITOBS(1) = JREF

          ZRFLAT = ROBHDR%HDR%LAT(ITOBS(1))
          ZRFLON = ROBHDR%HDR%LON(ITOBS(1))
          IRFOTP = ROBHDR%HDR%OBSTYPE(ITOBS(1))
          IRFDAT = ROBHDR%HDR%DATE(ITOBS(1))
          IRFETM = ROBHDR%HDR%TIME(ITOBS(1))
          IRFONM = ROBHDR%HDR%SEQNO(ITOBS(1))
          CLRFID = TRANSFER(ROBHDR%HDR%STATID(ITOBS(1)), CLRFID)

          CALL REFTIM(IRFDAT,IRFETM,IRF)

!           6.3   START THE INNER LOOP

          INNER_LOOP: DO JOBS = JREF+1,JEND(JSEQ)
            ITOBS(2) = JOBS

!           6.4   COLLECT AND TEST HEADER INFORMATION

!*             6.4.1   OBSERVATION TYPE (TRIVIAL)

            IOBTYP = ROBHDR%HDR%OBSTYPE(ITOBS(2))
            IF(IRFOTP /= IOBTYP) CYCLE INNER_LOOP

!*             6.4.2   STATION ID

            CLSTID = TRANSFER(ROBHDR%HDR%STATID(ITOBS(2)), CLSTID)
            IF(CLRFID /= CLSTID) CYCLE INNER_LOOP

!*             6.4.3   DISTANCE BETWEEN REPORTS

            ZOBLAT = ROBHDR%HDR%LAT(ITOBS(2))
            ZOBLON = ROBHDR%HDR%LON(ITOBS(2))
            IF ((ABS(ZOBLAT-ZRFLAT)+ABS(ZOBLON-ZRFLON))*RDEGREES > ZTZS(IVAR)) CYCLE INNER_LOOP

!*             6.4.4   DATE/TIME

            IOBDAT = ROBHDR%HDR%DATE(ITOBS(2))
            IOBETM = ROBHDR%HDR%TIME(ITOBS(2))
            CALL REFTIM(IOBDAT,IOBETM,ICU)

            IPR1 = ABS(IRF-IAN)
            IPR2 = ABS(ICU-IAN)

!           6.5   REJECT THE ONE WITH LOWER PRIORITY --> BLACKLIST ALL THE OBS PARAMETERS

            IND = 1
            IF (IPR1 < IPR2) IND = 2
            DO JBODY = ROBODY%REPORT_START_ROW(ITOBS(IND)),ROBODY%REPORT_END_ROW(ITOBS(IND))
              IFLG = ROBODY%BODY%DATUM_ANFLAG(JBODY)
              IFLG = KBIT1OU0(IFLG,1,NFLBLACK+4)
              ROBODY%BODY%DATUM_ANFLAG(JBODY) = IFLG
            ENDDO
            ROBHDR%HDR%REPORT_BLACKLIST(ITOBS(IND))=1.0_JPRB
            IF (IND == 1) LLEXIT_INNER_LOOP = .TRUE.

!           6.6   PRINT WHILE TESTING

            IF (NPRINTLEV >= 1) WRITE(NULOUT,'('' REDUNDANT '',A5,'' ID '',A8,'' AT '',&
             & 2(F7.2,1X),'' AN-TIME '',I8,1X,I6,''   REF DATA '',&
             & I4,''   OBS DATA '',I4)')&
             & CLTOBTYP(IVAR),CLSTID,ZOBLAT*RDEGREES,ZOBLON*RDEGREES,&
             & NANDAT,NANTIM,(IRF-IAN),(ICU-IAN)

            IF (LLEXIT_INNER_LOOP) THEN
              LLEXIT_INNER_LOOP = .FALSE.
              EXIT INNER_LOOP
            ENDIF

!-----------------------------------------------------------------------
!        8.       CLOSE THE LOOPS
!                 ---------------

          ENDDO INNER_LOOP

        ENDDO OUTER_LOOP

      ENDDO SEQUENCE_LOOP

    ENDIF ! iret

    IRET = YDODB%PUT(ROBHDR)
    IRETB = YDODB%PUT(ROBODY)

!-----------------------------------------------------------------------
!        9.       DEALOC
    DEALLOCATE(JSTA)
    DEALLOCATE(JEND)
!    DEALLOCATE(ZGL)

  ENDDO ! ivar
ELSE  ! IF (INBTOT == 0) THEN
  WRITE(NULOUT,'(''     NO DATA : EXIT FROM CAREDO '')')
ENDIF
    
!-----------------------------------------------------------------------

IRET = YDODB%SELECT('caredo_robhdr_2',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
CALL ROBHDR%SETUP_COL_POINTERS()
DO JOBS = 1,NOBTOTG
   IBOX=ROBHDR%HDR%SORTBOX(JOBS)
   ITYPO=ROBHDR%HDR%OBSTYPE(JOBS)
   IF (MNBOBO(IBOX,ITYPO) == 0) MPROBO(IBOX,ITYPO)=JOBS
   MNBOBO(IBOX,ITYPO)=MNBOBO(IBOX,ITYPO)+1
ENDDO
IBOX=MAXVAL(MNBOBO)
IF (IBOX > 4000 .AND. MYPROC==1) THEN
   WRITE(NULERR,*) ' ** WARNING : CAREDO --> TOO MUCH OBSERVATIONS BY BOX ** '
   WRITE(NULERR,*) ' **    SOME PROBLEMS MIGHT OCCUR IN CASGRA ! ** '
ENDIF
IRET = YDODB%PUT(ROBHDR)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAREDO',1,ZHOOK_HANDLE)

END SUBROUTINE CAREDO
