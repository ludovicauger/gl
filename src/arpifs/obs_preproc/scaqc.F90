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
!     2006-11 Hans Hersbach : add ASCAT
!     2007-10 Hans Hersbach : Add option for use of NSCAWSOLMAX ambiguities
!     2007-04 C.Payan : Use of YGOMS%TS (NICESEAMASK=1 case)
!                 in the Non-Quikscat case
!     2007-04 C.Payan : rain QC under NSCAT5_RQC control /1,2/=/rainc,dist2cone/
!                         Qscatt flag is now in MDBSCPFL (like others Scatt data) 
!     2007-04 C.Payan : control on number of "active" amb winds (exactly 2 sol)
!                        plus v-comp just after u-comp, made for all Scatt data
!                        (not only Qscat data) 
!     2007-06 C.Payan : changes in Quality Flags. Check of L2 Ascat data from
!                        KNMI added
!     2009-09 H.Hersbach : Add Oceansat-2
!     2010-05 H.Hersbach : Add QC for cellno out of range
!     2011-03 C.Payan : KNMI Oscat/Oceansat-2 product handling, base cy37_t1.03
!                         USE GOMS_MIX removed, no longer used
!     2012-10 C.Payan : base 38t1_bf, LOSCAT_OUTERSWATH_REJ added, 
!                         KNMI lsm and ice flags no longer used, in agreement with PUM 1.1
!     2014-12 C.Payan : base 40_op2, HSCAT and RSCAT added
<<<<<<< HEAD
!     2017-07 C.Payan : base 43t2, SSCAT added
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE PARERSCA , ONLY : JPOOCEANSAT2,JPHHY2A,JPRISS,JPOSCATSAT1
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
=======
!     2017-09 C.Payan/G. De Chiara : base 43R3, SSCAT added
!     2018-04 G. De Chiara : base 45r1, OSCAT3, FSCAT, WSCAT added
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE PARERSCA , ONLY : JPOOCEANSAT2,JPHHY2A,JPRISS,JPOSCATSAT1,JPOOCEANSAT3,JPHHY2B
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
>>>>>>> mf-CY46T1_bf.02

USE YOMCST   , ONLY : RPI
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI     ,RADIANS
USE YOMTHLIM , ONLY : NSCAMIN  ,NSCATWVC  ,NASCAWVC ,NNSCAWVC ,NQSCAWVC ,NOSCAWVC&
<<<<<<< HEAD
 & ,NHSCAWVC ,NRSCAWVC ,NSSCAWVC ,RSCAFAC ,RSCATDIS ,RASCADIS ,RNSCADIS ,RQSCADIS&
 & ,ROSCADIS ,RHSCADIS ,RRSCADIS ,RSSCADIS 
=======
 & ,NHSCAWVC ,NRSCAWVC ,NSSCAWVC , NFSCAWVC, NWSCAWVC&
 & ,RSCAFAC ,RSCATDIS ,RASCADIS ,RNSCADIS ,RQSCADIS&
 & ,ROSCADIS, RHSCADIS ,RRSCADIS ,RSSCADIS ,RFSCADIS ,RWSCADIS
>>>>>>> mf-CY46T1_bf.02
USE YOMDB
USE YOMCOCTP , ONLY : NSCATT ,NSCAT2 ,NSCAT3 ,NSCAT4 ,NSCAT5, NSCAT6, NSCAT7, NSCAT8,&
 & NSCAT2SQ   ,NSCAT3SQ ,NSCAT4SQ ,NSCAT5SQ ,NSCAT6SQ, NSCAT7SQ ,NSCAT8SQ
USE YOMNMEV  , ONLY : NR2EVENT ,ND1EVENT,NR1EVENT
USE YOMSCC   , ONLY : NTHINSCA ,NSCAT5_RQC ,NSCAWSOLMAX&
<<<<<<< HEAD
 & ,LQSCATAZI, LOSCATAZI, LHSCATAZI, LRSCATAZI ,LSSCATAZI&
 & ,LOSCAT_OUTERSWATH_REJ ,LHSCAT_OUTERSWATH_REJ ,LRSCAT_OUTERSWATH_REJ ,LSSCAT_OUTERSWATH_REJ
=======
 & ,LQSCATAZI ,LOSCATAZI ,LHSCATAZI ,LRSCATAZI ,LSSCATAZI ,LFSCATAZI ,LWSCATAZI&
 & ,LOSCAT_OUTERSWATH_REJ ,LHSCAT_OUTERSWATH_REJ ,LRSCAT_OUTERSWATH_REJ&
 & ,LSSCAT_OUTERSWATH_REJ ,LFSCAT_OUTERSWATH_REJ ,LWSCAT_OUTERSWATH_REJ
>>>>>>> mf-CY46T1_bf.02
USE YOMVAR   , ONLY : LMONITOR_OBSTATFC
USE MPL_MODULE
USE LOCAL_TRAFOS
USE VARNO_MODULE, ONLY : VARNO

IMPLICIT NONE

#include "abor1.intfb.h"
#include "cmoctmap.intfb.h"
#include "ngersta.intfb.h"
#include "srgevent.intfb.h"

!     DUMMY SCALARS
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_MODE 
INTEGER(KIND=JPIM) :: J,JOBS,JBODY,IDBREV2
INTEGER(KIND=JPIM) :: ICELLN,INSTA,IPOSM,ICDTYPE(KLEN),ISATID(KLEN),INBINS,ISUM,ISUM_TOTAL,&
 & ICDSQNO,IOTSQNO,IAMB,IBODY,IRSTA(4),IUBODIES,IVBODIES,IUV,IPRODCD,&
 & IAMBMAX,ISCATQC,IWVC_QC,IPROD_KNMI  
<<<<<<< HEAD
LOGICAL :: LLREJ,LL_TYPE(KLEN),LLQSCAT,LLOSCAT,LLHSCAT,LLRSCAT,LLSSCAT
=======
LOGICAL :: LLREJ,LL_TYPE(KLEN),LLQSCAT,LLOSCAT,LLHSCAT,LLRSCAT,LLSSCAT,LLFSCAT,LLWSCAT
>>>>>>> mf-CY46T1_bf.02
REAL(KIND=JPRB) :: ZAVD, ZDISTF, ZDIR(2) ,ZDIF,ZU,ZV
INTEGER(KIND=JPIM), ALLOCATABLE :: IGLNUM(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGLDIS(:), ZLIMIT(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"

#include "openmp_obs.h"
!     ------------------------------------------------------------------

!*       0.       INITIALIZE
!                 ----------
!*
!           0.2   Initialize according to CD_MODE

IF (LHOOK) CALL DR_HOOK('SCAQC',0,ZHOOK_HANDLE)
LLQSCAT=.FALSE.
LLOSCAT=.FALSE.
LLHSCAT=.FALSE.
LLRSCAT=.FALSE.
LLSSCAT=.FALSE.
<<<<<<< HEAD
=======
LLFSCAT=.FALSE.
LLWSCAT=.FALSE.
>>>>>>> mf-CY46T1_bf.02

IF(CD_MODE == 'ERS' )THEN
  INBINS=NSCATWVC
ELSEIF(CD_MODE == 'NSCAT' )THEN
  INBINS=NNSCAWVC
ELSEIF(CD_MODE == 'QSCAT' )THEN
  INBINS=NQSCAWVC
  LLQSCAT=.TRUE.
ELSEIF(CD_MODE == 'ASCAT' )THEN
  INBINS=NASCAWVC
ELSEIF(CD_MODE == 'OSCAT' )THEN
  INBINS=NOSCAWVC
  LLOSCAT=.TRUE.
ELSEIF(CD_MODE == 'HSCAT' )THEN
  INBINS=NHSCAWVC
  LLHSCAT=.TRUE.
ELSEIF(CD_MODE == 'RSCAT' )THEN
  INBINS=NRSCAWVC
  LLRSCAT=.TRUE.
ELSEIF(CD_MODE == 'SSCAT' )THEN
  INBINS=NSSCAWVC
  LLSSCAT=.TRUE.
<<<<<<< HEAD
=======
ELSEIF(CD_MODE == 'FSCAT' )THEN
  INBINS=NFSCAWVC
  LLRSCAT=.TRUE.
ELSEIF(CD_MODE == 'WSCAT' )THEN
  INBINS=NWSCAWVC
  LLSSCAT=.TRUE.
>>>>>>> mf-CY46T1_bf.02
ELSE
  WRITE(NULERR,'(''BAD CD_MODE IN SCAQC '',A5)') CD_MODE
  CALL ABOR1('SCAQC: BAD CD_MODE')
ENDIF

IPROD_KNMI=99
ALLOCATE(IGLNUM(INBINS))
ALLOCATE(ZGLDIS(INBINS))
ALLOCATE(ZLIMIT(INBINS))
IGLNUM(:) = 0_JPIM
ZGLDIS(:) = 0._JPRB
IF(CD_MODE == 'ERS')   ZLIMIT(:)=RSCAFAC*RSCATDIS(:)
IF(CD_MODE == 'ASCAT') ZLIMIT(:)=RSCAFAC*RASCADIS(:)
IF(CD_MODE == 'NSCAT') ZLIMIT(:)=RSCAFAC*RNSCADIS(:)
IF(CD_MODE == 'QSCAT') ZLIMIT(:)=RSCAFAC*RQSCADIS(:)
IF(CD_MODE == 'OSCAT') ZLIMIT(:)=RSCAFAC*ROSCADIS(:)
IF(CD_MODE == 'HSCAT') ZLIMIT(:)=RSCAFAC*RHSCADIS(:)
IF(CD_MODE == 'RSCAT') ZLIMIT(:)=RSCAFAC*RRSCADIS(:)
IF(CD_MODE == 'SSCAT') ZLIMIT(:)=RSCAFAC*RSSCADIS(:)
<<<<<<< HEAD
=======
IF(CD_MODE == 'FSCAT') ZLIMIT(:)=RSCAFAC*RFSCADIS(:)
IF(CD_MODE == 'WSCAT') ZLIMIT(:)=RSCAFAC*RWSCADIS(:)
>>>>>>> mf-CY46T1_bf.02

IF (KLEN == 0) GOTO 210

ICDTYPE(1:KLEN)   =  ROBHDR(1:KLEN,MDB_CODETYPE_AT_HDR)
ISATID(1:KLEN)    =  ROBHDR(1:KLEN,MDB_SATID_AT_SAT)

IF(CD_MODE == 'ERS' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT2
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT2,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT2SQ))
ELSEIF(CD_MODE == 'ASCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT3
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT3,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT3SQ))
ELSEIF(CD_MODE == 'NSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT4
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT4,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT4SQ))
ELSEIF(CD_MODE == 'QSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT5
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT5,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT5SQ))
ELSEIF(CD_MODE == 'OSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT6 .AND.&
    & (ISATID(1:KLEN) == JPOOCEANSAT2 .OR. ISATID(1:KLEN) == JPOOCEANSAT3)
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT6,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT6SQ))
ELSEIF(CD_MODE == 'HSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT6 .AND.&
    & (ISATID(1:KLEN) == JPHHY2A .OR. ISATID(1:KLEN) == JPHHY2B)
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT6,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT6SQ))
ELSEIF(CD_MODE == 'RSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT6 .AND. ISATID(1:KLEN) == JPRISS
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT6,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT6SQ))
ELSEIF(CD_MODE == 'SSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT6 .AND. ISATID(1:KLEN) == JPOSCATSAT1
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT6,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT6SQ))
<<<<<<< HEAD
ENDIF
=======
ELSEIF(CD_MODE == 'FSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT7
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT7,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT7SQ))
ELSEIF(CD_MODE == 'WSCAT' )THEN
  LL_TYPE(1:KLEN) = ICDTYPE(1:KLEN) == NSCAT8
  CALL CMOCTMAP('CODETOSQ',NULOUT,NSCATT,NSCAT8,IOTSQNO,ICDSQNO)
  IAMBMAX=MAX(2,NSCAWSOLMAX(NSCAT8SQ))
ENDIF 
>>>>>>> mf-CY46T1_bf.02

WRITE(NULOUT,'('' *** PERFORM GLOBAL '',A5,'' QUALITY CONTROL '')') CD_MODE
WRITE(NULOUT,*) ' Total and type-restricted # of DATA: ',KLEN,COUNT(LL_TYPE)
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!*       1.       Calculate the distance locally
!                 ------------------------------

!           1.0   Loop the observations

OBS_LOOP1: DO JOBS = 1, KLEN
  IF(.NOT.LL_TYPE(JOBS)) CYCLE OBS_LOOP1

!*          1.0.1   Find out producer code, observation pointers, cell number,
!                   Home-Made ProductFlag and ProducerFlag
  IPRODCD= ROBHDR(JOBS,MDB_INSTTYPE_AT_HDR)
  IPOSM  = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
  ICELLN = ROBHDR(JOBS,MDBSCCNO)
!ABS function allows to resolve the RMDI=-NMDI case, with the rejection of data
  ISCATQC= ABS(NINT(ROBHDR(JOBS,MDBSCPFL)  ))
  IWVC_QC= ABS(NINT(ROBHDR(JOBS,MDB_WVC_QF)))

!*          1.1   Some generic QC

!*          1.1.0 Reject report if cellno is out of range

  IF (ICELLN<1 .OR. ICELLN>INBINS) THEN
     ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
     ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%BAD_PRACTICE)
     CYCLE OBS_LOOP1
  ENDIF

!*          1.1.1 Assimilate up to first NSCAWSOLMAX solutions
!                 Note that lower limits may have been hard coded
!                 in the preceding SCATIN routines.
  IUBODIES=0_JPIM
  IVBODIES=0_JPIM
  BODIES_LOOP: DO IBODY = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
     IF     (ROBODY(IBODY,MDBVNM)==VARNO%SCATU) THEN
       IUBODIES=IUBODIES+1
       IUV     =IUBODIES
     ELSEIF (ROBODY(IBODY,MDBVNM)==VARNO%SCATV) THEN
       IVBODIES=IVBODIES+1
       IUV     =IVBODIES
     ELSE
       IUV=0_JPIM
     ENDIF
     IF (IUV>IAMBMAX) THEN
          ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
          ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%LEVELS2MANY)
     ENDIF
  ENDDO BODIES_LOOP

!*          1.1.2 Reject report if less than two ambiguous winds or one v-comp missing
  IF (IUBODIES<2 .OR. IVBODIES<2 .OR. IUBODIES/=IVBODIES) THEN
     ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
     ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%BAD_PRACTICE)
     CYCLE OBS_LOOP1
  ENDIF


<<<<<<< HEAD
!*          1.2   QuikScat/Oceansat-2/HY-2A/RapidSCAT/ScatSat-1 section
=======
!*          1.2   QuikScat/Oceansat-2-3/HY-2A-B/RapidSCAT/ScatSat-1 section
>>>>>>> mf-CY46T1_bf.02
  IF(LLQSCAT.OR.LLOSCAT.OR.LLHSCAT.OR.LLRSCAT.OR.LLSSCAT) THEN

!*          1.2.1 Blacklist Scat data at the swath edges
!                 This could be taken care of by the BLACKLIST

! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738 <-- QuikSCAT
! x x x x                                                             x x x x
<<<<<<< HEAD
! 1 2 3 4 5 6 7 8 9101112131415161718192021222324252627282930313233343536     <-- Oceansat-2
! x x x x                                                        x x x x
! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738 <-- HY-2A SCAT (HSCAT)
! x x x x                                                             x x x x
! 1 2 3 4 5 6 7 8 9101112131415161718192021                                   <-- RapidSCAT (RSCAT))
! x x                                  x x  
! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738 <-- ScatSat-1 (SSCAT)
! x x x x                                                             x x x x
=======
! 1 2 3 4 5 6 7 8 9101112131415161718192021222324252627282930313233343536     <-- Oceansat-2/3
! x x x x                                                        x x x x
! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738 <-- HY-2A/B SCAT (HSCAT)
! x x x x                                                             x x x x
! 1 2 3 4 5 6 7 8 9101112131415161718192021                                   <-- RapidSCAT (RSCAT))
! x x                                  x x  
! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738 <-- ScatSAT-1 (SSCAT)
! x x x x                                                            x x x x
! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738 <-- CFOSAT (FSCAT) !!! GDC TESTING VALUES
! x x x x                                                            x x x x
! 1 2 3 4 5 6 7 8 91011121314151617181920212223242526272829303132333435363738 <-- FY-3E (WSCAT) !!! GDC TESTING VALUES
! x x x x                                                            x x x x
>>>>>>> mf-CY46T1_bf.02

    IF( (LLQSCAT.AND.(ICELLN <= 4 .OR.  ICELLN >= 35)) .OR. &
      & (LOSCAT_OUTERSWATH_REJ.AND.LLOSCAT.AND. (ICELLN<= 4 .OR. ICELLN>= 33)) .OR. &
      & (LHSCAT_OUTERSWATH_REJ.AND.LLHSCAT.AND. (ICELLN<= 4 .OR. ICELLN>= 35)) .OR. &
      & (LRSCAT_OUTERSWATH_REJ.AND.LLRSCAT.AND. (ICELLN<= 2 .OR. ICELLN>= 20)) .OR. &
<<<<<<< HEAD
      & (LSSCAT_OUTERSWATH_REJ.AND.LLSSCAT.AND. (ICELLN<= 4 .OR. ICELLN>= 35))) THEN
=======
      & (LSSCAT_OUTERSWATH_REJ.AND.LLSSCAT.AND. (ICELLN<= 4 .OR. ICELLN>= 35)) .OR. &
      & (LFSCAT_OUTERSWATH_REJ.AND.LLFSCAT.AND. (ICELLN<= 4 .OR. ICELLN>= 35)) .OR. &     !!! GDC TESTING VALUES
      & (LWSCAT_OUTERSWATH_REJ.AND.LLWSCAT.AND. (ICELLN<= 4 .OR. ICELLN>= 35))) THEN     !!! GDC TESTING VALUES
>>>>>>> mf-CY46T1_bf.02
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      IDBREV2 = ROBHDR(JOBS,MDBREV2)
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(3,IOTSQNO),1)
      ROBHDR(JOBS,MDBREV2) = IDBREV2
    ENDIF

!*          1.2.2 Reject Scat winds if the directions of the wind
!*                solutions are not sufficiently diverse.
!*                This algorithm assumes that the first two wind solutions are 
!*                the most likely one, and its most ant-parallel one.
!*                Is taken care of in subroutines QSCATIN/OSCATIN/KSCATIN.

    IF( (LLQSCAT.AND.LQSCATAZI) .OR.&
       &(LLOSCAT.AND.LOSCATAZI) .OR.&
       &(LLHSCAT.AND.LHSCATAZI) .OR.&
       &(LLRSCAT.AND.LRSCATAZI) .OR.&
<<<<<<< HEAD
       &(LLSSCAT.AND.LSSCATAZI) ) THEN
=======
       &(LLSSCAT.AND.LSSCATAZI) .OR.&
       &(LLFSCAT.AND.LFSCATAZI) .OR.&
       &(LLWSCAT.AND.LWSCATAZI)) THEN
>>>>>>> mf-CY46T1_bf.02
      BODY_LOOP1: DO JBODY = 1, 4, 2
        IBODY = MLNKH2B(JOBS)+(JBODY-1)
        ZU   = ROBODY(IBODY  ,MDBVAR)
        ZV   = ROBODY(IBODY+1,MDBVAR)
        IAMB = (JBODY+1)/2
        IF(ZU /= RMDI .AND. ZV /= RMDI) THEN
          ZDIR(IAMB) = UV2DD(ZU, ZV)*RADIANS
        ELSE
          WRITE(NULERR,'(''  SCAQC:: ERROR CONDITION...'')')
          WRITE(NULERR,'(''         JBODY IAMB ZU ZV ='',&
           & 2I4,2I6,2E16.4)') JBODY,IAMB,ZU,ZV  
          IF (.NOT. LMONITOR_OBSTATFC) CALL ABOR1('ERROR IN SCAQC.  CANNOT COMPUTE SCAT WIND DIRECTIONS.')
        ENDIF
      ENDDO BODY_LOOP1

<<<<<<< HEAD
!     Reject report if wind direction difference is less than +/- 135 degrees
=======
!           1.2.3 Reject report if wind direction difference is less than +/- 135 degrees
>>>>>>> mf-CY46T1_bf.02
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      ZDIF = RPI - ABS(RPI - ABS(ZDIR(1) - ZDIR(2)))
      IF(ZDIF <  3._JPRB*RPI/4._JPRB) THEN
        ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
        IDBREV2 = ROBHDR(JOBS,MDBREV2)
        CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(2,IOTSQNO),1)
        ROBHDR(JOBS,MDBREV2) = IDBREV2
      ENDIF
      ENDIF
    ENDIF

<<<<<<< HEAD
!*          1.2.3 Reject QuikSCAT/OCEANSAT data (home-made wind processing case)
=======
!*          1.2.4 Reject QuikSCAT/OCEANSAT data (home-made wind processing case)
>>>>>>> mf-CY46T1_bf.02
!*                when more than one 25km box is rain contaminated
!*                do not discriminate on number of 25-cells that
!*                were removed due to rain contamination

    LLREJ = .FALSE.
    IF(NSCAT5_RQC == 1) THEN
      IF(IBITS(ISCATQC,0,3) > 1_JPIM)  LLREJ=.TRUE.

!*          1.2.5 Reject QuikSCAT data 
!*                when for one or more 25-cells
!*                the distance-to-cone flag is set.

    ELSEIF(NSCAT5_RQC == 2) THEN
      IF (IBITS(ISCATQC,3,3)/=0_JPIM) LLREJ=.TRUE.
    ELSE
      WRITE(NULOUT,'(''0WRONG NSCAT5_RQC specified'',I2)')NSCAT5_RQC      
      CALL ABOR1('ERROR IN SCATQC')      
    ENDIF
    IF(LLREJ) THEN
         ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
         IDBREV2 = ROBHDR(JOBS,MDBREV2)
         CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(NSCAT5_RQC+3,IOTSQNO),1)
         ROBHDR(JOBS,MDBREV2) = IDBREV2
    ENDIF

<<<<<<< HEAD
!*          1.2.5 Quality flags checking
=======
!*          1.2.6 Quality flags checking
>>>>>>> mf-CY46T1_bf.02

    LLREJ = .FALSE.

! Reject QuikSCAT/Oceansat-2 data when global instrument-performance is set
! (home-made product)
    IF (IBITS(ISCATQC,6,1)==1_JPIM) LLREJ = .TRUE.

! CHECK QUALITY FLAG from KNMI (according to Oscat Product User Manual,
! Eumetsat Sea-Ice SAF, Version 1.1, June 2012) 
! /12,11,10,9/=/Monitoring Flag, Monitoring Value, KNMI QC (rain), Var QC/
    IF ( IPRODCD == IPROD_KNMI )&
      & LLREJ=(.NOT.BTEST(IWVC_QC,12).AND.BTEST(IWVC_QC,11)).OR.&
             & BTEST(IWVC_QC,10).OR. BTEST(IWVC_QC, 9)

    IF (LLREJ) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
      ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%QC_FAILED)
    ENDIF

  ELSE
!*          1.3   Select the report - Non-QuikSCAT case

    CALL NGERSTA(INT(ROBHDR(JOBS,MDBRST)),INSTA,IRSTA)
    IF(IRSTA(2) == 1.OR.IRSTA(3) == 1.OR.IRSTA(4) == 1) CYCLE OBS_LOOP1
  ENDIF

!*          1.4  Across-wise Thinning

  IF(CD_MODE == 'ERS') THEN
! In case NTHINSCA=4:
! 1 2 3 4 5 6 7 8 910111213141516171819
!     x       x       x       x       x
    IF(MOD(ICELLN-3,NTHINSCA) /= 0) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
<<<<<<< HEAD
      !ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%THINNED) !CP
      !CP nr1event%redundant is the usual flag for thinning (check for example in new_thinner.F90) 
      !CP consequently, nr1event%thinned might be removed, also in ODB (see with Peter L)
      ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%REDUNDANT)
      IDBREV2 = ROBHDR(JOBS,MDBREV2) !CP also redundant with report_event1.redundant@hdr (odb column), might be also removed?
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(1,IOTSQNO),1) !CP to remove?
      ROBHDR(JOBS,MDBREV2) = IDBREV2 !CP to remove?
=======
      ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%REDUNDANT)
      IDBREV2 = ROBHDR(JOBS,MDBREV2) !CP also redundant with report_event1.redundant@hdr (odb column), might be it removed?
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(1,IOTSQNO),1) !CP to remove?
      ROBHDR(JOBS,MDBREV2) = IDBREV2 !CP to remove? Should be checked by EC/other users (MetO?)
>>>>>>> mf-CY46T1_bf.02
    ENDIF
  ENDIF


  IF(CD_MODE == 'ASCAT') THEN
! In case NTHINSCA=4:
! 1 2 3 4 5 6 7 8 9101112131415161718192021 222324252627282930313233343536373839404142
! x       x       x       x       x       x  x       x       x       x       x       x

    IF(MOD(MIN(ICELLN-1,INBINS-ICELLN),NTHINSCA) /= 0) THEN
      ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
<<<<<<< HEAD
      !ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%THINNED) !CP as for ERS thinning
      ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%REDUNDANT)
      IDBREV2 = ROBHDR(JOBS,MDBREV2) !CP removal (as for ERS)?
=======
      ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%REDUNDANT)
      IDBREV2 = ROBHDR(JOBS,MDBREV2) !CP removal (as for ERS)? To check!
>>>>>>> mf-CY46T1_bf.02
      CALL SRGEVENT('SET E',IDBREV2,NR2EVENT(1,IOTSQNO),1) !CP removal?
      ROBHDR(JOBS,MDBREV2) = IDBREV2 !CP removal?
    ENDIF

    LLREJ=.FALSE.
!   CHECK QUALITY FLAG DETERMINED BY IN-HOUSE WIND INVERSION (ASCATIF)
!   Determined in BATOR for the French part, without Eumetsat QF (not tuned yet)
!   To be possibly fine-tuned after more data has become available
!   Switch off for early data since EUMETSAT did not fill QC-flags yet
!   besides, all data looks o.k. anyway.
!   IF( ISCATQC /= 0._JPIM ) LLREJ=.TRUE.
!   CHECK QUALITY FLAG from KNMI (according to Ascat Wind Product Manual, Sea
!   Ice SAF, Version 1.0, March 2007) + Land presence (replace land test of
!   in-house QF (test recommended by ECMWF), made in ASCATIF (not amb winds produced)
!   and excluded with the KNMI data)
!   /18,17,16/=/Product Monitoring Flag, KNMI QC, Var QC/
    IF ( IPRODCD == IPROD_KNMI )&
      & LLREJ=BTEST(IWVC_QC,18).OR.BTEST(IWVC_QC,17).OR.BTEST(IWVC_QC,16).OR.(ISCATQC /= 0_JPIM)

    IF (LLREJ) THEN
       ROBHDR(JOBS,MDBRST)  = ZCHSTAT_REJECT( ROBHDR(JOBS,MDBRST))
       ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%QC_FAILED)
       CYCLE OBS_LOOP1
    ENDIF

  ENDIF


!*          1.5   Pick up the first residual 

  ZDISTF = ROBODY(MLNKH2B(JOBS),MDBSCRES)
  IF(ZDISTF == RMDI) CYCLE OBS_LOOP1

!*          1.6   Add the distance

! ZDISTF<0 in ASCAT L2 KNMI product means sigma0 obs is OUTSIDE the cone
  IF(CD_MODE == 'ERS' .OR. CD_MODE == 'ASCAT') ZDISTF = SQRT(ABS(ZDISTF))
  IGLNUM(ICELLN) = IGLNUM(ICELLN) + 1_JPIM
  ZGLDIS(ICELLN) = ZGLDIS(ICELLN) + ZDISTF

!*          1.6   Close the loop over observations

ENDDO OBS_LOOP1

!*
!     ------------------------------------------------------------------

!        2.       SUM GLOBALLY AND CHECK
!                 ----------------------

!*          2.1   SUM GLOBALLY, ACROSS PROCESSORS

210  CONTINUE

IF (CD_MODE == 'ERS' .OR. CD_MODE == 'ASCAT'  .OR. CD_MODE == 'NSCAT' ) THEN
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
    IF(CD_MODE == 'ERS' .AND. MOD(J-3,NTHINSCA) /= 0) CYCLE
    IF(CD_MODE =='ASCAT'.AND. MOD(MIN(J-1,INBINS-J),NTHINSCA) /= 0) CYCLE

    ZAVD = 0.0_JPRB
    IF(IGLNUM(J) > 0) ZAVD = ZGLDIS(J)/IGLNUM(J)
    ISUM = ISUM + IGLNUM(J)
    IF(ZAVD > ZLIMIT(J) .AND. IGLNUM(J) > NSCAMIN) LLREJ=.TRUE.

    WRITE(NULOUT,'(4X,I8,1X,I7,2X,2(F8.2,3X),L2)')&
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
          ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%QC_FAILED)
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

#include "openmp_obs_undef.h"

END SUBROUTINE SCAQC
