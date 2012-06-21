      SUBROUTINE JOCOST(KV,KOBSTYPE,KABNOB,PDEP,POM1DEP,KCONT
     &                 ,PAQC,PLQC,LDQC,PJOV,PJOC,PQCW,POM1DEPQC
     &                 ,LDCORI,PCORM,KCORDIM)

!**** JOCOST - ADD UP CONTRIBUTION TO THE COST FUNCTION

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        TO ADD A CONTRIBUTION TO THE COST FUNCTION.
!        INCLUDING SCATTEROMETER COST FUNCION
!        INCLUDING VARIATIONAL QC

!**   INTERFACE
!     ---------

!        CALL JOCOST(KV,KOBSTYPE,PDEP,POM1DEP,KCONT
!                   ,PAQC,PLQC,LDQC,PJOV,PJOC,PQCW
!                   ,LDCORI,PCORM,KCORDIM)
!     WHERE KV     : Offset to second set of data (ie pointing from U to V) 
!           KOBSTYPE: OBSERVATION TYPE
!           KABNOB : OBS. NUMBER
!           PDEP   : OBS. DEPARTURES
!           POM1DEP: O-1*DEPARTURE
!           KCONT  : TOTAL NO. OF DEPARTURES
!           PAQC   : PROBABILITY FOR GROSS ERROR
!           PLQC   : RANGE OF POSSIBLE VALUES (-PL*sigmaO,+PL*sigmaO)
!           LDQC   : SWITCH FOR VARIATIONAl QC
!           PJOV   : VALUE OF THE COST FUNCTION
!           PJOC   : COUNTER OF THE COST FUNCTION
!           PQCW   : Variational QC weight
!           POM1DEPQC: O-1*DEPARTURE weighted by QC (output)
!           LDCORI  : SWITCH TO SAY THAT DATA ARE CORRELATED
!           PCORM  : CORRELATION MATRIX OF OBSERVATION ERROR
!           KCORDIM: DIMENSION OF PCORM

!**   METHOD
!     ------

!        ADD UP FOUND CONTRIBUTION TO THE J0 AT THE APPROPIRIATE J0
!     ARRAY POSITION AS WELL AS UPDATE THE OBS. COUNTER.
!        VARQC:
!     CORRELATED DATA ARE TREATED SEPARATELY IN THE ROUTINE JOPDF.
!     FOR WIND DATA JO-VARQC IS A COMBINATION OF U AND V.
!     THE ROUTINE JOPDF COULD BE USED FOR UN-CORRELATED DATA TOO.
!     BUT WOULD BE A LITTLE BIT MORE EXPENSIVE

!**   MODIFICATIONS
!     -------------

!     951025 Erik Andersson      Introducing Variational QC
!     960207 Erik Andersson      Incorporating Scat in SURFACEO
!     960326 Mike Fisher         Quadratic cost for scatt if LQSCATT
!     960708 Erik Andersson      Fujitsu vectorisation

!     ------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXNVO
      USE YOMANCS  , ONLY : RMDI     ,RSQRT2PI
      USE YOMLUN   , ONLY : NULERR
      USE YOMCOCTP , ONLY : NSCATT
      USE YOMCOSJO , ONLY : LQSCATT
      USE YOMCOSJO1, ONLY : FJOS

      IMPLICIT LOGICAL(L)
      REAL
     & PDEP(5*NMXNVO)    ,POM1DEP(5*NMXNVO)
     &,PQCW(5*NMXNVO)    ,POM1DEPQC(5*NMXNVO)
     &,PAQC(5*NMXNVO)    ,PLQC(5*NMXNVO)
     &,PCORM(KCORDIM,KCORDIM)
      REAL
     & ZFJOS(KCONT)
      LOGICAL LDQC

!*    ------------------------------------------------------------------

!*       1.       INITIALIZE
!                 ----------

      LLSCAT=KOBSTYPE.EQ.NSCATT .AND. .NOT.LQSCATT
      ZFJO=0.

!*          1.1   CHECK THAT VAR-QC PARAMETERS NOT MISSING

      IF(LDQC) THEN
        LLRMDI=.FALSE.
        DO J=1,KCONT
          LLRMDI=LLRMDI .OR. PAQC(J).EQ.RMDI .OR. PLQC(J).EQ.RMDI
        ENDDO
        IF(LLRMDI) THEN
          WRITE(NULERR,*) ' VAR-QC PARAMETERS MISSING IN JOCOST',
     &        ' OBSERVATION TYPE= ',KOBSTYPE
          CALL ABOR1('JOCOST:VAR-QC PARAMETERS MISSING')
        ENDIF
      ENDIF

!*    ------------------------------------------------------------------

!*       2.       COST FUNCTION EVALUATION (NORMAL CASE)
!*                NOT CORRELATED OR NO VARQC

      IF(.NOT.LDCORI .OR. .NOT.LDQC .OR. KV.NE.0) THEN

!*          2.1   SCAT REQUIRES TWO AMBIGUOUS WINDS, U AND V

        IF(LLSCAT) THEN
          IF(KV.EQ.0 .OR. KCONT.NE.2)
     &     CALL ABOR1('SCAT REQUIRES TWO AMBIGUOUS WINDS, U AND V')
        ENDIF

!*          2.2   NORMAL QUADRATIC COST FUNCTION
!*                ADD V CONTRIBUTION IF REQUESTED (KV.NE.0)

        DATA_LOOP1: DO J=1,KCONT
          ZFJOS(J)=PDEP(J)*POM1DEP(J)
          IF(KV.NE.0) THEN
            ZFJOS(J)=ZFJOS(J)+PDEP(J+KV)*POM1DEP(J+KV)
          ENDIF
        ENDDO DATA_LOOP1

!*          2.3   SCATTEROMETER JO IS A COMBINATION OF FIRST
!*                AND SECOND AMBIGUOUS WINDS.

        IF(LLSCAT) THEN
          IP=4
          ZJ1P=ZFJOS(1)**IP
          ZJ2P=ZFJOS(2)**IP
          ZFJOS(2)=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))**(1./IP)
          IST=2
        ELSE
          IST=1
        ENDIF

!*          2.4   VARIATIONAL QC MODIFIES JO AND GIVES A NEW (A POSTERIORI)
!*                ESTIMATE OF THE PROBABILITY OF GROSS ERROR (=1.-PQCW).
!*                PQCW IS A FACTOR REDUCING THE VALUE OF THE GRADIENT
!*                AND SO CAN BE INTERPRETED AS A QC-WEIGHT.
!                 ZPGE=PROB GROSS ERROR (PRIOR)
!                 ZPNGE=PROB OF NOT HAVING GROSS ERROR (PRIOR)
!                 The factor 0.5 in ZEMJON and 2. in ZFJOS are unfortunate
!                 and due to the ECMWF definition of JO as -2*log(pdf),
!                 twice the value it should be!
!                (This is OK since JB and JC are defined similarly)

        IF(LDQC) THEN
          QC_LOOP: DO J=IST,KCONT
            IF(KV.EQ.0) THEN
              ZPNGE=1.-PAQC(J)
              ZPGE=1.-ZPNGE
              ZNORM=RSQRT2PI/(2.*PLQC(J))
            ELSE
              ZPNGE=(1.-PAQC(J))*(1.-PAQC(J))
              ZPGE=1.-ZPNGE
              ZNORM=RSQRT2PI*RSQRT2PI/(4.*PLQC(J)*PLQC(J))
            ENDIF
            ZAOB=ZPGE*ZNORM/ZPNGE
            ZEMJON=EXP(-0.5*ZFJOS(J))
            ZFJOS(J)=-2.*LOG( (ZAOB + ZEMJON)/(ZAOB + 1.) )
            PQCW(J)=1.-ZAOB/(ZAOB+ZEMJON)

!*          2.4.1 BY DOING THE MULTIPLICATION BY PQCW HERE, WE
!*                DON'T NEED TO PASS PQCW TO THE ADJOINT
!*                AND WE DON'T NEED TO RE-CALCULATE VARQC IN ADJOINT!
!*                POM1DEPQC SIMPLY TAKES THE PLACE OF POM1DEP IN PPGRAD.
!*                POM1DEPQC=PDEP if no QC and no obs error correlation!

            POM1DEPQC(J)=POM1DEP(J)*PQCW(J)
          ENDDO QC_LOOP
        ELSE
          NOQC_LOOP: DO J=IST,KCONT
            PQCW(J)=1.
            POM1DEPQC(J)=POM1DEP(J)
          ENDDO NOQC_LOOP
        ENDIF

!*          2.5   ADD JO-CONTRIBUTIONS

        ZFJO=SUM(ZFJOS(IST:KCONT))

!*          2.6   PUT QC-INFO FOR V-COMPONENT, TOO

        IF(KV.NE.0) THEN
!OCL NOVREC
          DATA_LOOP2: DO J=IST,KCONT
            PQCW(J+KV)=PQCW(J)
            POM1DEPQC(J+KV)=POM1DEP(J+KV)*PQCW(J+KV)
          ENDDO DATA_LOOP2
        ENDIF

!*          2.7   INCREASE JO DATA COUNTER
!*                FOR SCAT PUT QC-INFO FOR FIRST AMBIG WIND, TOO

        IF(LLSCAT) THEN
          ZFJC=KCONT
          PQCW(1)        =PQCW(2)
          POM1DEPQC(1)   =POM1DEP(1)*PQCW(1)
          PQCW(1+KV)     =PQCW(2+KV)
          POM1DEPQC(1+KV)=POM1DEP(1+KV)*PQCW(1+KV)
        ELSE
          IF(KV.EQ.0) THEN
            ZFJC=KCONT
          ELSE
            ZFJC=2.*KCONT
          ENDIF
        ENDIF

!*    ------------------------------------------------------------------

!*       3.       COST FUNCTION EVALUATION CORRELATED CASE
!*                NOT CODED FOR U/V WIND COMPONENTS, SO KV=0
!*                USED ONLY FOR R/S HEIGHT DATA AT ECMWF

      ELSE
        ZPDF=1.
        ZAMP=1.
        CALL JOPDF(KCONT,PDEP,PCORM,KCORDIM
     &            ,PAQC,PLQC,ZPDF,ZAMP,PQCW,POM1DEPQC)
        ZFJO=-2.*LOG(ZPDF/ZAMP)
        ZFJC=KCONT
      ENDIF

!*    ------------------------------------------------------------------

!*       4.       ADD TO THE JO-TABLE, VALUE AND COUNT


      PJOV=PJOV + ZFJO
      PJOC=PJOC + ZFJC

!*    ------------------------------------------------------------------

!*       5.       ADD TO THE REAL (REPRODUCIBLE) COST FUNCTION


      FJOS(KABNOB) = FJOS(KABNOB) + ZFJO
!*
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE JOCOST
