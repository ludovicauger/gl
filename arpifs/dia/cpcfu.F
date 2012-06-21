      SUBROUTINE CPCFU(KIDIA,KFDIA,KSTC,KENDC,KPCT,KSTGLO,LDFSTEP,
     &    PDIFCQ, PDIFCS, PDIFTQ, PDIFTS,
     &    PFCCQL, PFCCQN, PFCSQL, PFCSQN,
     &    PFPLCL, PFPLCN, PFPLSL, PFPLSN,
     &    PFRMH,  PFRSO , PFRSOC, PFRTH , PFRTHC, PFDIS,
     &    PSTRCU, PSTRCV, PSTRDU, PSTRDV, PSTRTU, PSTRTV,
     &    PDELP,PNEB,PQICE,PQLI,PRES,PSNS,PSVT,PQ,PWS,PFEVL,PFEVN,
     &    PCLCT,PCLCH,PCLCM,PCLCL,PCLCC,
     &    PFCLL,PFCLN,PFCS,PFONTE,PFCHSP,PFLWSP,PRUISS,PRUISP,
     &    PFEVV,PFTR,PRUISL,PFRSODS,PFRSOPS,PFRSOPT,PFRTHDS)

!**** *CPCFU* - CUMUL OF FLUX DIAGNOSTICS.

!     Purpose.
!     --------
!           DIAGNOSTICS OF PHYSICAL FLUXES.

!**   Interface.
!     ----------
!        *CALL* *CPCFU*

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KSTABUF                - KSTABUF(JGL) FOR LATITUDE JGL        (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS             (INPUT)


!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        O. CLARY

!     Modifications.
!     --------------
!        Original : 06/92 D'APRES CUMCO
!        MODIFIED BY C. DREVETON 17/06/92
!        MODIFIED BY C. DREVETON 29/03/93 (Liquid and solid humidity)
!        MODIFIED BY E. BAZILE   24/03/94 (Flux de condensation)
!        MODIFIED BY E. BAZILE   11/02/94 (Surface Fluxes)
!        MODIFIED BY R. EL KHATIB 18/08/93 (Partial cloudiness)
!        MODIFIED BY R. EL KHATIB 07/03/94 (LREACFU)
!        MODIFIED BY M. DEQUE 27/06/96 (New test for clear sky)
!        MODIFIED BY JPh.PIEDELIEVRE 07/03/97 (Distributed Memory)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NDGSAL   ,NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : LIOCFU
      USE YOMDYN   , ONLY : TSTEP
      USE YOMIOS   , ONLY : NIOCFU   ,NPCKFCF  ,NEXPBCF
      USE YOMPHY   , ONLY : LCONDWT  ,LNEIGE   ,LOZONE   ,LSOLV
      USE YOMCFU   , ONLY : NFRRC    ,NFDCFU   ,LCUMFU   ,LREACFU  ,
     &            LSTRD    ,LSTRC    ,LSTRT    ,LFPLC    ,LFPLS    ,
     &            LFR      ,LNEB     ,LAMIP    ,LRAYS    ,LNEBTT   ,
     &            LFSF     ,LFSOIL   ,LNEBPAR  ,LTSTRD   ,LTSTRC   ,
     &            LTSTRT   ,LTFPLC   ,LTFPLS   ,LTFR     ,LTNEB
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RG
      USE YOMCT3   , ONLY : NSTEP
      USE YOMTOPH  , ONLY : NTRADI
      USE YOMGFUB  , ONLY : NLENGFUB ,NSTAGFUB ,GFUBUF
      USE PTRGFU   , ONLY : MSTRDU   ,MSTRDV   ,MSTRCU   ,MSTRCV   ,
     &            MFDICQ   ,MFDICS   ,MSTRTU   ,MSTRTV   ,MFDITQ   ,
     &            MFDITS   ,MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN   ,
     &            MFCCQL   ,MFCCQN   ,MFCSQL   ,MFCSQN   ,MFRSO    ,
     &            MFRTH    ,MFNEB    ,MWS      ,MSNS     ,MQTOT    ,
     &            MFNEBT   ,MOZONT   ,MSPRES   ,MFCL     ,MFCS     ,
     &            MFDISH   ,MFTOPH   ,MQICE    ,MQLI     ,MFRSOC   ,
     &            MFRTHC   ,MFRSOPS  ,MFRSOPT  ,MFRSODS  ,MFRTHDS  ,
     &            MFCLL    ,MFCLN    ,MFEVL    ,MFEVN    ,MFONTE   ,
     &            MFCHSP   ,MFEVV    ,MFLWSP   ,MFTR     ,MRUISL   ,
     &            MRUISP   ,MRUISS   ,MNEBCON  ,MNEBHAU  ,MNEBMOY  ,
     &            MNEBBAS

      IMPLICIT LOGICAL (L)


      REAL PDIFCQ(NPROMA,0:NFLEVG), PDIFCS(NPROMA,0:NFLEVG)
      REAL PDIFTQ(NPROMA,0:NFLEVG), PDIFTS(NPROMA,0:NFLEVG)
      REAL PFCCQL(NPROMA,0:NFLEVG), PFCCQN(NPROMA,0:NFLEVG)
      REAL PFCSQL(NPROMA,0:NFLEVG), PFCSQN(NPROMA,0:NFLEVG)
      REAL PFPLCL(NPROMA,0:NFLEVG), PFPLCN(NPROMA,0:NFLEVG)
      REAL PFPLSL(NPROMA,0:NFLEVG), PFPLSN(NPROMA,0:NFLEVG)
      REAL PFRMH (NPROMA)
      REAL PFRSO (NPROMA,0:NFLEVG),PFRSOC(NPROMA,0:1)
      REAL PFRTH (NPROMA,0:NFLEVG),PFRTHC(NPROMA,0:1),PFDIS(NPROMA)
      REAL PSTRCU(NPROMA,0:NFLEVG)
      REAL PSTRCV(NPROMA,0:NFLEVG), PSTRDU(NPROMA,0:NFLEVG)
      REAL PSTRDV(NPROMA,0:NFLEVG), PSTRTU(NPROMA,0:NFLEVG)
      REAL PSTRTV(NPROMA,0:NFLEVG)
      REAL PDELP(NPROMA,NFLEVG),PNEB   (NPROMA,NFLEVG),PRES(NPROMA)
      REAL PQICE(NPROMA,NFLEVG),PQLI   (NPROMA,NFLEVG)
      REAL PSNS (NPROMA),PSVT(NPROMA,NFLEVG),PQ(NPROMA,NFLEVG)
      REAL PWS(NPROMA), PFEVL(NPROMA), PFEVN(NPROMA)
      REAL PFCLL(NPROMA),PFCLN(NPROMA),PFCS(NPROMA)
      REAL PFONTE(NPROMA),PFCHSP(NPROMA),PFLWSP(NPROMA),PRUISS(NPROMA)
      REAL PRUISP(NPROMA),PFEVV(NPROMA),PFTR(NPROMA),PRUISL(NPROMA)
      REAL PFRSODS(NPROMA)
      REAL PFRSOPS(NPROMA),PFRSOPT(NPROMA),PFRTHDS(NPROMA)
      REAL PCLCT(NPROMA), PCLCH(NPROMA), PCLCM(NPROMA)
      REAL PCLCL(NPROMA), PCLCC(NPROMA)


!     local array

      REAL ZGFU(NPROMA,NFDCFU)

!     Interface for using sc2rdg and sc2wrg

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE


!     ------------------------------------------------------------------

!*    1.    READ IN ACC. FIELDS A


!*    1.1   READ IN FIELDS
      LLREAD=(.NOT.LDFSTEP.OR.LREACFU)

      CALL SC2RDG(NPROMA,KPCT,NFDCFU,NIOCFU,NDGSAL,
     &GFUBUF,NLENGFUB,NSTAGFUB(KPCT)+(KSTGLO-1)*NFDCFU,LIOCFU,
     &KSTC,KENDC,NPCKFCF,NEXPBCF,ZGFU)

!*    1.2   ZERO FIELD IF FIRST CALL
      IF (LDFSTEP.AND..NOT.LREACFU) THEN
        ZGFU=0.
      ENDIF

!     ------------------------------------------------------------------

!*    2.    ACCUMULATE FLUXES.
!              ------------------

      IF (LCUMFU)THEN
! LAST PRESSURE LAYER GREATER THAN 850 HPA, 550 HPA
        CALL SEAPRE(85000.,INF850,STPRE,NFLEVG)
        CALL SEAPRE(55000.,INF550,STPRE,NFLEVG)
! FULL LEVEL CLOSEST TO 850 HPA, 550 HPA
        INF850=INF850-1
        INF550=INF550-1
        IF (LSTRD)THEN
!JPH BE CAREFUL! THAT ROUTINE CAN'T WORK FOR INFLEV=NFLEVG 
!JPH BECAUSE ZGFU AND GFUBUF DIMENSIONS!!!!!!!!!!!!!!!!!!!
          IF (LTSTRD)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTSTRD)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,JLEV+MSTRDU)=
     &        ZGFU(JROF,JLEV+MSTRDU)+PSTRDU(JROF,IJLEV)*TSTEP
              ZGFU(JROF,JLEV+MSTRDV)=
     &        ZGFU(JROF,JLEV+MSTRDV)+PSTRDV(JROF,IJLEV)*TSTEP
            ENDDO
          ENDDO
        ENDIF
        IF (LSTRC)THEN
          IF (LTSTRC)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTSTRC)THEN
              IJLEV1=JLEV
              IJLEV2=JLEV
            ELSE
              IJLEV1=INF550
              IJLEV2=INF850
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,JLEV+MSTRCU)=
     &        ZGFU(JROF,JLEV+MSTRCU)+PSTRCU(JROF,IJLEV1)*TSTEP
              ZGFU(JROF,JLEV+MSTRCV)=
     &        ZGFU(JROF,JLEV+MSTRCV)+PSTRCV(JROF,IJLEV1)*TSTEP
              ZGFU(JROF,JLEV+MFDICQ)=
     &        ZGFU(JROF,JLEV+MFDICQ)+PDIFCQ(JROF,IJLEV2)*TSTEP
              ZGFU(JROF,JLEV+MFDICS)=
     &        ZGFU(JROF,JLEV+MFDICS)+PDIFCS(JROF,IJLEV2)*TSTEP
            ENDDO
          ENDDO
        ENDIF
        IF (LFSF.OR.LSTRT)THEN
          IF (LTSTRT)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTSTRT)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,JLEV+MSTRTU)=
     &        ZGFU(JROF,JLEV+MSTRTU)+PSTRTU(JROF,IJLEV)*TSTEP
              ZGFU(JROF,JLEV+MSTRTV)=
     &        ZGFU(JROF,JLEV+MSTRTV)+PSTRTV(JROF,IJLEV)*TSTEP
            ENDDO
          ENDDO
        ENDIF
        IF (LSTRT)THEN
          IF (LTSTRT)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTSTRT)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,JLEV+MFDITQ)=
     &        ZGFU(JROF,JLEV+MFDITQ)+PDIFTQ(JROF,IJLEV)*TSTEP
              ZGFU(JROF,JLEV+MFDITS)=
     &        ZGFU(JROF,JLEV+MFDITS)+PDIFTS(JROF,IJLEV)*TSTEP
            ENDDO
          ENDDO
        ENDIF
        IF (LFPLC)THEN
          IF (LTFPLC)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTFPLC)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,JLEV+MFPLCL)=
     &        ZGFU(JROF,JLEV+MFPLCL)+PFPLCL(JROF,IJLEV)*TSTEP
              IF (LCONDWT)THEN
                ZGFU(JROF,JLEV+MFCCQL)=
     &           ZGFU(JROF,JLEV+MFCCQL)+PFCCQL(JROF,IJLEV)*TSTEP
              ENDIF
              IF (LNEIGE)THEN
                ZGFU(JROF,JLEV+MFPLCN)=
     &           ZGFU(JROF,JLEV+MFPLCN)+PFPLCN(JROF,IJLEV)*TSTEP
                IF (LCONDWT)THEN
                  ZGFU(JROF,JLEV+MFCCQN)=
     &             ZGFU(JROF,JLEV+MFCCQN)+PFCCQN(JROF,IJLEV)*TSTEP
                ENDIF
              ENDIF
            ENDDO
          ENDDO
        ENDIF
        IF (LFPLS)THEN
          IF (LTFPLS)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTFPLS)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,JLEV+MFPLSL)=
     &        ZGFU(JROF,JLEV+MFPLSL)+PFPLSL(JROF,IJLEV)*TSTEP
              IF (LCONDWT)THEN
                ZGFU(JROF,JLEV+MFCSQL)=
     &           ZGFU(JROF,JLEV+MFCSQL)+PFCSQL(JROF,IJLEV)*TSTEP
              ENDIF
              IF (LNEIGE)THEN
                ZGFU(JROF,JLEV+MFPLSN)=
     &           ZGFU(JROF,JLEV+MFPLSN)+PFPLSN(JROF,IJLEV)*TSTEP
                IF (LCONDWT)THEN
                  ZGFU(JROF,JLEV+MFCSQN)=
     &             ZGFU(JROF,JLEV+MFCSQN)+PFCSQN(JROF,IJLEV)*TSTEP
                ENDIF
              ENDIF
            ENDDO
          ENDDO
        ENDIF
        IF (LFR)THEN
          IF (LTFR)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=1
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTFR)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=MAX(NTRADI-1,NFLEVG*JLEV)
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU (JROF,JLEV+MFRSO)=
     &        ZGFU (JROF,JLEV+MFRSO)+PFRSO (JROF,IJLEV)*TSTEP
              ZGFU (JROF,JLEV+MFRTH)=
     &        ZGFU (JROF,JLEV+MFRTH)+PFRTH (JROF,IJLEV)*TSTEP
            ENDDO
          ENDDO
        ENDIF
        IF (LNEB)THEN
          IF (LTNEB)THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=1
          ENDIF
          DO JLEV=1,INFLEV
            IF (LTNEB)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=INF550
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,JLEV+MFNEB-1)=
     &        ZGFU(JROF,JLEV+MFNEB-1)+PNEB(JROF,IJLEV)*TSTEP
            ENDDO
          ENDDO
        ENDIF
        IF (LNEBTT) THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,MFNEBT)=ZGFU(JROF,MFNEBT)+PCLCT(JROF)*TSTEP
          ENDDO
        ENDIF
        IF (LFSF)THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,MFCLL)=ZGFU(JROF,MFCLL)+PFCLL(JROF)*TSTEP
            ZGFU(JROF,MFCLN)=ZGFU(JROF,MFCLN)+PFCLN(JROF)*TSTEP
            ZGFU(JROF,MFEVL)=ZGFU(JROF,MFEVL)+PFEVL(JROF)*TSTEP
            ZGFU(JROF,MFEVN)=ZGFU(JROF,MFEVN)+PFEVN(JROF)*TSTEP
          ENDDO
        ENDIF

        IF (LFSOIL) THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,MFONTE)=ZGFU(JROF,MFONTE)+PFONTE(JROF)*TSTEP
            ZGFU(JROF,MFCHSP)=ZGFU(JROF,MFCHSP)+PFCHSP(JROF)*TSTEP
            ZGFU(JROF,MFLWSP)=ZGFU(JROF,MFLWSP)+PFLWSP(JROF)*TSTEP
            ZGFU(JROF,MRUISS)=ZGFU(JROF,MRUISS)+PRUISS(JROF)*TSTEP
            ZGFU(JROF,MRUISP)=ZGFU(JROF,MRUISP)+PRUISP(JROF)*TSTEP
          ENDDO
          IF (LSOLV) THEN
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,MFEVV)=ZGFU(JROF,MFEVV)+PFEVV(JROF)*TSTEP
              ZGFU(JROF,MFTR)=ZGFU(JROF,MFTR)+PFTR(JROF)*TSTEP
              ZGFU(JROF,MRUISL)=ZGFU(JROF,MRUISL)+
     &         PRUISL(JROF)*TSTEP
            ENDDO
          ENDIF
        ENDIF

        IF (LFSF.OR.LAMIP)THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,MFCS)=ZGFU(JROF,MFCS)+PFCS(JROF)*TSTEP
          ENDDO
        ENDIF

        IF (LAMIP) THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,MWS)=ZGFU(JROF,MWS)+PWS (JROF)*TSTEP
            ZGFU(JROF,MSNS)=ZGFU(JROF,MSNS)+PSNS(JROF)*TSTEP
            ZGFU(JROF,MSPRES)=ZGFU(JROF,MSPRES)+PRES(JROF)*TSTEP
            ZGFU(JROF,MFCL)=ZGFU(JROF,MFCL)+
     &       (PFCLL(JROF)+PFCLN(JROF))*TSTEP
            ZGFU(JROF,MFDISH)=ZGFU(JROF,MFDISH)+PFDIS(JROF)*TSTEP
            ZGFU(JROF,MFTOPH)=ZGFU(JROF,MFTOPH)+PFRMH(JROF)*TSTEP
          ENDDO
          DO JNIV=1,NFLEVG
            DO JROF=KIDIA,KFDIA
              ZGFU(JROF,MQTOT)=ZGFU(JROF,MQTOT)
     &            +PQ(JROF,JNIV)*PDELP(JROF,JNIV)/RG*TSTEP
              ZGFU(JROF,MQICE)=ZGFU(JROF,MQICE)
     &            +PQICE(JROF,JNIV)*PDELP(JROF,JNIV)/RG*TSTEP
              ZGFU (JROF,MQLI)=ZGFU (JROF,MQLI)
     &            +PQLI(JROF,JNIV)*PDELP(JROF,JNIV)/RG*TSTEP
              IF (LOZONE) THEN
                ZGFU(JROF,MOZONT)=ZGFU(JROF,MOZONT)
     &           +PSVT(JROF,JNIV)
     &           *PDELP(JROF,JNIV)/RG*TSTEP
              ENDIF
            ENDDO
          ENDDO
        ENDIF
        IF ((NFRRC.NE.0).AND.(MOD(NSTEP,NFRRC).EQ.0))THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,0+MFRSOC)=ZGFU(JROF,0+MFRSOC)
     &       +PFRSOC(JROF,0)*TSTEP*NFRRC
            ZGFU(JROF,1+MFRSOC)=ZGFU(JROF,1+MFRSOC)
     &       +PFRSOC(JROF,1)*TSTEP*NFRRC
            ZGFU(JROF,0+MFRTHC)=ZGFU(JROF,0+MFRTHC)
     &       +PFRTHC(JROF,0)*TSTEP*NFRRC
            ZGFU(JROF,1+MFRTHC)=ZGFU(JROF,1+MFRTHC)
     &       +PFRTHC(JROF,1)*TSTEP*NFRRC
          ENDDO
        ENDIF
        IF (LRAYS) THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,MFRSODS)=ZGFU(JROF,MFRSODS)
     &       +PFRSODS(JROF)*TSTEP
            ZGFU(JROF,MFRSOPS)=ZGFU(JROF,MFRSOPS)
     &       +PFRSOPS(JROF)*TSTEP
            ZGFU(JROF,MFRSOPT)=ZGFU(JROF,MFRSOPT)
     &       +PFRSOPT(JROF)*TSTEP
            ZGFU(JROF,MFRTHDS)=ZGFU(JROF,MFRTHDS)
     &       +PFRTHDS(JROF)*TSTEP
          ENDDO
        ENDIF
        IF (LNEBPAR) THEN
          DO JROF=KIDIA,KFDIA
            ZGFU(JROF,MNEBCON)=ZGFU(JROF,MNEBCON)
     &       +PCLCC(JROF)*TSTEP
            ZGFU(JROF,MNEBHAU)=ZGFU(JROF,MNEBHAU)
     &       +PCLCH(JROF)*TSTEP
            ZGFU(JROF,MNEBMOY)=ZGFU(JROF,MNEBMOY)
     &       +PCLCM(JROF)*TSTEP
            ZGFU(JROF,MNEBBAS)=ZGFU(JROF,MNEBBAS)
     &       +PCLCL(JROF)*TSTEP
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.    WRITE OUT ACC. FIELDS .
!              -----------------------


!*    3.1   WRITE OUT FIELDS
      CALL SC2WRG(NPROMA,KPCT,NFDCFU,NIOCFU,NDGSA,
     &GFUBUF,NLENGFUB,NSTAGFUB(KPCT)+(KSTGLO-1)*NFDCFU,LIOCFU,
     &KSTC,KENDC,NPCKFCF,NEXPBCF,ZGFU)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPCFU
