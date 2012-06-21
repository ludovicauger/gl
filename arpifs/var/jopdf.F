      SUBROUTINE JOPDF(KCONT,PDEP,PCORM,KCORDIM,PAQC,PLQC
     &                ,PPDF,PAMP,PQCW,POM1DEPQC)

!**** JOPPF - COMPUTE PDF (PROBABILITY DENSITY FUNCTION)

!     E. Andersson           ECMWF           95-12-07

!     PURPOSE
!     -------

!        TO CALCULATE PDF FOR VARQC, CORRELATED OBSERVATIONS
!     OUTSIDE THIS ROUTINE JO CAN BE CALCULATED AS
!     JO=-2*LOG(PPDF/PAMP)

!**   INTERFACE
!     ---------

!       CALL JOPDF (KCONT,PDEP,PCORM,PAQC,PLQC,PPDF,PAMP,PQCW,POM1DEPQC)
!     WHERE KCONT  : Number of correlated data
!           PDEP   : Obs normalized departures
!           PCORM  : Obs error correlation matrix O
!           KCORDIM: Dimension of PCORM
!           PAQC   : PROBABILITY FOR GROSS ERROR
!           PLQC   : RANGE OF POSSIBLE VALUES (-PL*sigmaO,+PL*sigmaO)
!           PPDF   : Calculated PDF
!           PAMP   : Amplitude (at all obs dep=0.) of PDF
!           PQCW   : QC-weight 1.- accepted, 0.-rejected
!           POM1DEPQC: O-1*DEPARTURE weighted by QC

!**   METHOD
!     ------

!        VARIATIONAL QUALITY CONTROL FOR CORRELATED DATA INVOLVES COMPUTING
!     2^N TERMS, WHERE N IS THE NUMBER OF CORRELATED DATA. THE TERMS REPRESENT
!     EVERY POSSIBLE COMBINATION OF REJECTION/KEEPING THE INDIVIDUAL DATA.
!     THIS SUBROUTINE COMPUTES ACCURATELY, THE MOST DOMINANT TERMS AND
!     SIMPLIFIES THE REST. THIS IS CONTROLLED BY 'NODRQC'.
!     NODRQC=0 GIVES A VARQC WHICH WILL EITHER KEEP ALL OR REJECT ALL DATA
!     NODRQC=1 CAN REJECT NONE/ONE/ALL OF THE DATA, BUT NOT COMBINATIONS OF DATA
!     NODRQC=2 CAN REJECT NONE/ONE/TWO/ALL DATA, BUT NOT THREE OR MORE, etc.

!     TO BE PERFECTLY CORRECT PPDF AND PAMP SHOULD BE DIVIDED BY PROD(SIGMA_O).
!     BUT JO IS A FUNCTION OF THE RATIO BETWEEN PPDF AND PAMP, SO THE
!     NON-DIMENIONAL PPDF AND PAMP WILL DO JUST AS WELL. THIS IS POSSIBLE
!     ONLY BECAUSE PL IS SPECIFIED AS A MULTIPLE OF SIGMA_O. CHOOSING SUCH A 
!     DEFINITION OF PL MAKES VARQC INDEPENDENT OF SIGMA_O.

!**   MODIFICATIONS
!     -------------

!     E. Andersson : 96-07-04 Replace MINV with NAG routines
!     ------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXNVO
      USE YOMANCS  , ONLY : RSQRT2PI
      USE YOMCOSJO , ONLY : NODRQC1  ,NODRQC2
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)
      REAL
     & PCORM   (KCORDIM,KCORDIM)
     &,PQCW    (NMXNVO)        ,PDEP(NMXNVO)        
     &,PAQC    (NMXNVO)        ,PLQC(NMXNVO)        
     &,POM1DEPQC(NMXNVO)
      REAL
     & ZOM1DEP (NMXNVO)        ,ZDEP(NMXNVO)
     &,ZCORM   (NMXNVO,NMXNVO)
!EA  3,ZSCRAT  (3*NMXNVO)
      INTEGER
     & IREJX(NMXNVO),IX(NMXNVO),ITERMSO(0:NMXNVO),IPEG(0:NMXNVO)
      DOUBLE PRECISION
     & ZPROB                     ,ZPROBE
     &,ZKSQRT2PI(0:NMXNVO)
      LOGICAL LLFIRST
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

      LLFIRST=.TRUE.
      ZEPS    =1.E-14
      ZEPS    =ZEPS*NMXNVO*NMXNVO

!*          1.1   PRECOMPUTE
!*                IN     - NUMBER OF DATA
!*                IODRQC - LARGEST NO OF REJ TO ACCOUNT FOR
!*           These are double precision because PAQC**JN is a
!*           very small number

      IN=KCONT
      IODRQC=MIN(NODRQC1,IN)

      ZKSQRT2PI(0)=1.
      DO JN=1,IN
        ZKSQRT2PI(JN)=ZKSQRT2PI(JN-1)*RSQRT2PI
      ENDDO

!* Jump here in the case we need to do a second calc. with more terms
 111  CONTINUE
      PAMP=0.
      PPDF=0.
      DO JN=1,IN
        PQCW(JN)=0.
        POM1DEPQC(JN)=0.
      ENDDO

!*          1.2   NUMBER OF TERMS (COMBINATIONS) OF REJECTING
!*                J DATA (UP TO IODRQC)

      ITERMSO(0)=1
      ITERMSS=ITERMSO(0)
      DO J=1,IODRQC
        ITERMSO(J)=ITERMSO(J-1)*(IN+1-J)/J
        ITERMSS=ITERMSS+ITERMSO(J)
      ENDDO
      IF(IODRQC.NE.IN) THEN
        ITERMSO(IODRQC+1)=1
        ITERMSS=ITERMSS+ITERMSO(IODRQC+1)
      ENDIF
      IF(.NOT.LLFIRST)
     &    WRITE(NULOUT,*) ' No of terms: ',ITERMSS
!*
!     ------------------------------------------------------------------

!        2.       COMPUTE PDF
!                 -----------


!*          2.0   LOOP OVER ALL CASES (EVENTS)
!*                ITERM  - COUNTER FOR THE TERMS TO BE TREATED ACCURATELY
!*                ZPROB  - DIAGNOSTIC. SUM OF PROB OF ALL CASES=1.

      ITERM=0
      ZPROB=0.

      DO JODR=0,MIN(IODRQC+1,IN)
        INREJ=JODR
        IF(JODR.EQ.IODRQC+1) INREJ=IN

        DO JJP=1,INREJ
          IPEG(JJP)=MIN(JJP,INREJ-1)
        ENDDO

        DO J=1,ITERMSO(JODR)
          DO JN=1,IN
            IREJX(JN)=0
          ENDDO

!*          2.1   IREJX INDICATES WHICH INREJ DATA ARE REJECTED
!*                FOR THIS EVENT
!*                IT LOOKS COMPLICATED BUT IT WORKS FOR ALL
!*                VALUES OF NODRQC AND IN (and it is cheap!)

          IF(JODR.EQ.1) THEN
            IREJX(J)=1
          ELSEIF(JODR.NE.0) THEN
            IPC=INREJ
            PEG_LOOP: DO JJP=INREJ,1,-1
              IF(IPEG(JJP)+1.LE.IN-(INREJ-JJP)) THEN
                IPC=JJP
                EXIT PEG_LOOP
              ENDIF
            ENDDO PEG_LOOP
            IPEG(IPC)=IPEG(IPC)+1
            DO JJP=IPC+1,INREJ
              IPEG(JJP)=IPEG(JJP-1)+1
            ENDDO
            DO JJP=1,INREJ
              IREJX(IPEG(JJP))=1
            ENDDO
          ENDIF

!*          2.2   IX     - IS AN INDEX TO DATA KEPT
!*                ZPGE   - PROB OF GROSS ERROR
!*                ZPNGE  - PROB OF NOT HAVING A GROSS ERROR

          IK=0
          ZPNGE=1.
          ZPGE=1.
          Z2L=1.
          DO JN=1,IN
            IF(IREJX(JN).EQ.0) THEN
              IK=IK+1
              IX(IK)=JN
              ZPNGE=ZPNGE*(1.-PAQC(JN))
            ELSE
              ZPGE=ZPGE*PAQC(JN)
              Z2L=Z2L*(2.*PLQC(JN))
            ENDIF
          ENDDO

          INKEEP=IN-INREJ
          ITERM=ITERM+1

!*          2.3   PROBABILITY OF THIS EVENT
!*                THE LAST TERM IS ASSIGNED THE SUM OF PROBABILITIES
!*                OF ALL THE NEGLECTED TERMS

          IF(ITERM.EQ.ITERMSS) THEN
            ZPROBE=1.-ZPROB
          ELSE
            ZPROBE=ZPNGE*ZPGE
          ENDIF
          ZPROB=ZPROB+ZPROBE

!*          2.5   CONTRACT THE O-MATRIX TO CONTAIN THE NON-REJECTED
!*                DATA ONLY.
!*                THEN INVERT IT AND FIND DETERMINANT
!*                THEN COMPUTE MULTI-DIMENSIONAL GAUSSIAN

          IF(INKEEP.EQ.0) THEN
            ZG=0.
            ZDETO=1.
          ELSEIF(INKEEP.EQ.1) THEN
            JK=1
            ZDEP(JK)=PDEP(IX(JK))
            ZOM1DEP(JK)=ZDEP(JK)
            ZG=ZDEP(JK)*ZOM1DEP(JK)
            ZDETO=1.
          ELSE
            DO JK2=1,INKEEP
              DO JK1=1,INKEEP
                ZCORM(JK1,JK2)=PCORM(IX(JK1),IX(JK2))
              ENDDO
              ZDEP(JK2)=PDEP(IX(JK2))
              ZOM1DEP(JK2)=ZDEP(JK2)
            ENDDO
!EA         CALL MINV(ZCORM,INKEEP,NMXNVO,ZSCRAT,ZDETO,ZEPS,0,1)
!EA         CALL MXVA(ZCORM,NMXNVO,1,ZDEP,1,ZOM1DEP,1,INKEEP,INKEEP)
            INFO=0
            CALL F07FDF('L',INKEEP,ZCORM,NMXNVO,INFO)
            IF(INFO.NE.0) CALL ABOR1('JOPDF: CHOLESKI ERROR')
            CALL F07FEF('L',INKEEP,1,ZCORM,NMXNVO,ZOM1DEP,NMXNVO,INFO)
            IF(INFO.NE.0) CALL ABOR1('JOPDF: INVERSION ERROR')
            ZDETO=1.
            DO JK=1,INKEEP
              ZDETO=ZDETO*ZCORM(JK,JK)*ZCORM(JK,JK)
            ENDDO

            ZG=0.
            DO JK=1,INKEEP
              ZG=ZG+ZDEP(JK)*ZOM1DEP(JK)
            ENDDO
          ENDIF
          ZG=EXP(-0.5*ZG)

!*          2.6   READY TO COMPUTE PDF AND ITS AMPLITUDE.
!*                CONTRIBUTION FROM THIS TERM

          ZAMP=ZPROBE/(Z2L*ZKSQRT2PI(INKEEP)*SQRT(ZDETO))
          ZPDF=ZAMP*ZG
          PAMP=PAMP+ZAMP
          PPDF=PPDF+ZPDF

!EA   WRITE(NULOUT,'(I6,2F14.11,3E12.5,2I3,2X,20I2)')
!EA  1             J,ZPROBE,ZPROB,ZG,ZDETO,ZPDF,INKEEP,INREJ
!EA  2            ,(IREJX(JN),JN=1,MIN(IN,20))

!*          2.7   COMPUTE QC-WEIGHT
!*                THIS IS DONE WITHIN THE SAME ROUTINE BECAUSE IT COMES 
!*                ALMOST FOR FREE

          IK=0
          DO JN=1,IN
            IF(IREJX(JN).EQ.0) THEN
              IK=IK+1
              PQCW(JN)=PQCW(JN)+ZPDF
              POM1DEPQC(JN)=POM1DEPQC(JN)+ZPDF*ZOM1DEP(IK)
            ENDIF
          ENDDO

!*          2.8   END OF LOOPS OVER CASES

        ENDDO
      ENDDO
!EA   WRITE(NULOUT,'(1x,A,I5,4E15.5)') ' ITERM: ',ITERM,PPDF,PAMP
!EA  1                         ,PPDF/PAMP,-2.*LOG(PPDF/PAMP)

!*
!     ------------------------------------------------------------------

!        3.       THE QC-WEIGHT IS DIVIDED BY PDF
!                 -------------------------------

      ZQCSUM=0.
      DO JN=1,IN
        PQCW(JN)=PQCW(JN)/PPDF
        POM1DEPQC(JN)=POM1DEPQC(JN)/PPDF
        ZQCSUM=ZQCSUM+(1.-PQCW(JN))
      ENDDO

!*
!     ------------------------------------------------------------------

!        4.       DO THE WHOLE THING AGAIN WITH INCREASED
!                 IODRQC IF SOME REJ FOUND
!                 ---------------------------------------

      IF(ZQCSUM.GT.0.5 .AND. LLFIRST
     &   .AND. IODRQC.LT.NODRQC2 .AND. IN.GT.IODRQC) THEN
        LLFIRST=.FALSE.
        IODRQC=MIN(NODRQC2,IN)
        GOTO 111
      ENDIF

!*
!     ------------------------------------------------------------------

!        9.       RETURN
!                 ------

      RETURN
      END SUBROUTINE JOPDF
