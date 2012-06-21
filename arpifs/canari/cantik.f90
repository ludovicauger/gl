      SUBROUTINE CANTIK
!-----------------------------------------------------------------------
!  CANTIK : Statistiques sommaires a l'issue du controle de qualite
!  ------   des observations
!
!  auteur        : Ph.Caille 05/92
!  modifications : Ph.Caille 03/96  passage du CMAFOC au CMAFOC
!-----------------------------------------------------------------------
!  Sequence d'appel     : CALL CANTIK
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------
!-----------------------------------------------------------------------
      USE PARDIMO  , ONLY : JPNOTP
      USE PARCMA   , ONLY : JPMXVAR
      USE QAPAVU   , ONLY : JPNVX
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV   ,NCMTLA   ,
     &            NCMSTD
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMRDFL  ,NCMFLG   ,NCMPPP
      USE YOMCOCTP , ONLY : NSYNOP   ,NTEMP
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMLUN   , ONLY : NULOUT
      USE QAKEKI   , ONLY : NDBPAF   ,NDBPACQ  ,NCQFCO   ,NCQFPC   ,
     &            NCQFPI   ,NCQFIN   ,NCQECO   ,NCQEPC   ,NCQEPI   ,
     &            NCQEIN   ,NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN   ,
     &            NCLNIN
      USE QAVARA   , ONLY : NVXINV
      USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
      USE YOMANCS  , ONLY : RMDI
      USE YOMMP    , ONLY : MYPROC
      USE QACTEX   , ONLY : LAERH2Q
      IMPLICIT LOGICAL (L)
      LOGICAL   LLH2Q
      CHARACTER CLONE(0:JPNVX)*14,CLLINO(JPNOTP,7)*9
      INTEGER   IWTOTL(JPNOTP,0:JPNVX), IWCORL(JPNOTP,0:JPNVX)
      INTEGER   IWCQ1L(JPNOTP,0:JPNVX), IWCQ2L(JPNOTP,0:JPNVX)
      INTEGER   IWCQ3L(JPNOTP,0:JPNVX), IWCQ4L(JPNOTP,0:JPNVX)
      INTEGER   IWCQ5L(JPNOTP,0:JPNVX)
      INTEGER   IWTOTG(JPNOTP,0:JPNVX), IWCORG(JPNOTP,0:JPNVX)
      INTEGER   IWCQ1G(JPNOTP,0:JPNVX), IWCQ2G(JPNOTP,0:JPNVX)
      INTEGER   IWCQ3G(JPNOTP,0:JPNVX), IWCQ4G(JPNOTP,0:JPNVX)
      INTEGER   IWCQ5G(JPNOTP,0:JPNVX)
      INTEGER   IOBSLNL(JPNOTP), IOBSLNG(JPNOTP)
      INTEGER   IOLINOL(JPNOTP,7), IOLINOG(JPNOTP,7)
      INTEGER   ITOTW(0:JPNVX),  ICORW(0:JPNVX)
      INTEGER   IINCW1(0:JPNVX), IINCW2(0:JPNVX), IINCW3(0:JPNVX)
      INTEGER   IINCW4(0:JPNVX), IINCW5(0:JPNVX)
      INTEGER   IADWH(500),IADWQ(500),IADWT(500),IADWU(500),IADWV(500)
      REAL      ZPPPH(500),ZPPPQ(500),ZPPPT(500),ZPPPU(500),ZPPPV(500)
      REAL      ZWTOT(JPNOTP,0:JPNVX),  ZWCOR(JPNOTP,0:JPNVX)
      REAL      ZWINC1(JPNOTP,0:JPNVX), ZWINC2(JPNOTP,0:JPNVX)
      REAL      ZWINC3(JPNOTP,0:JPNVX), ZWINC4(JPNOTP,0:JPNVX)
      REAL      ZWINC5(JPNOTP,0:JPNVX)
      REAL      ZTOTW(0:JPNVX),  ZCORW(0:JPNVX)
      REAL      ZINCW1(0:JPNVX), ZINCW2(0:JPNVX), ZINCW3(0:JPNVX)
      REAL      ZINCW4(0:JPNVX), ZINCW5(0:JPNVX)

#include "fcobs.h"
#include "qabitu.h"

      CLONE(0) = ' divers       '
      CLONE(1) = ' geopotentiel '
      CLONE(2) = ' temperature  '
      CLONE(3) = ' vent zonal   '
      CLONE(4) = ' vent meridien'
      CLONE(5) = ' epaisseur    '
      CLONE(6) = ' humidite     '
      CLONE(7) = ' SST          '
      CLONE(8) = ' neige et RR  '
      IOBSLNL = 0
      IWTOTL  = 0
      IWCORL  = 0
      IWCQ1L  = 0
      IWCQ2L  = 0
      IWCQ3L  = 0
      IWCQ4L  = 0
      IWCQ5L  = 0
      ZWTOT   = 0.
      ZWCOR   = 0.
      ZWINC1  = 0.
      ZWINC2  = 0.
      ZWINC3  = 0.
      ZWINC4  = 0.
      ZWINC5  = 0.
      IOLINOL = 0
      CLLINO  = '         '
      ITOTW   = 0
      ICORW   = 0
      IINCW1  = 0
      IINCW2  = 0
      IINCW3  = 0
      IINCW4  = 0
      IINCW5  = 0
      ZTOTW   = 0.
      ZCORW   = 0.
      ZINCW1  = 0.
      ZINCW2  = 0.
      ZINCW3  = 0.
      ZINCW4  = 0.
      ZINCW5  = 0.
      IZERO   = 0
      IUN     = 1

!-----------------------------------------------------------------------
!  - 1 -  Ecriture du flag "code final" au niveau parametre
!         et calculs divers
!         -------------------------------------------------

      DO JT = 1 , JPNOTP
      LLH2Q = .FALSE.
        IF ( MNBOTP(JT).EQ.0 ) CYCLE
        IF ( ( JT.EQ.NSYNOP .OR. JT.EQ.NTEMP ) .AND. LAERH2Q ) 
     &    LLH2Q = .TRUE.
        DO JO = 1 , MNBOTP(JT)
          IADO   = MOBPNT( MPROTP(JT) + JO )

          IF ( LELAM .AND. ROBSAR(IADO+NCMTLA).EQ.RMDI ) CYCLE

! Retrait des obs appartenant au halo dans le cas distribue
! sur plusieurs processeurs.
          IF (LMESSP.AND.(NPROC.GT.1)) THEN
            ISTD = INTREA(ROBSAR(IADO+NCMSTD))
            IHALO = KBITLU(ISTD,9,1)
            IF (IHALO.EQ.1) CYCLE
          ENDIF

          ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
          ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
          INBWAG = INTREA(ROBSAR(IADO+NCMNLV))
          IOLN   = 0
!
!  saisie d'informations utilisees lors du controle de coherence des codes
!  des humidites specifiques des SYNOPs et des TEMPs et des couples de
!  composantes du vent
!  
          IADWH  = 0
          IADWQ  = 0
          IADWT  = 0
          IADWU  = 0
          IADWV  = 0
          ZPPPH  = 0.
          ZPPPQ  = 0.
          ZPPPT  = 0.
          ZPPPU  = 0.
          ZPPPV  = 0.
          INBH   = 0
          INBQ   = 0
          INBT   = 0
          INBU   = 0
          INBV   = 0
          DO JW = 1 , INBWAG
            IADW = IADO + ICMHLN + (JW-1)*ICMBLN
            IVNM = INTREA(ROBSAR(IADW+NCMVNM))
            IF ( IVNM.EQ.NVNUMB(5) .OR. IVNM.EQ.NVNUMB(7) ) THEN
              INBH        = INBH + 1
              IADWH(INBH) = JW
              ZPPPH(INBH) = ROBSAR(IADW+NCMPPP)
            ELSE IF ( IVNM.EQ.NVNUMB(63) ) THEN
              INBQ        = INBQ + 1
              IADWQ(INBQ) = JW
              ZPPPQ(INBQ) = ROBSAR(IADW+NCMPPP)
            ELSE IF ( IVNM.EQ.NVNUMB(8) .OR. IVNM.EQ.NVNUMB(10) ) THEN
              INBT        = INBT + 1
              IADWT(INBT) = JW
              ZPPPT(INBT) = ROBSAR(IADW+NCMPPP)
            ELSE IF ( IVNM.EQ.NVNUMB(1) .OR. IVNM.EQ.NVNUMB(56) ) THEN
              INBU        = INBU + 1
              IADWU(INBU) = JW
              ZPPPU(INBU) = ROBSAR(IADW+NCMPPP)
            ELSE IF ( IVNM.EQ.NVNUMB(2) .OR. IVNM.EQ.NVNUMB(57) ) THEN
              INBV        = INBV + 1
              IADWV(INBV) = JW
              ZPPPV(INBV) = ROBSAR(IADW+NCMPPP)
            ELSE
              CYCLE
            ENDIF
          ENDDO

          DO JW = 1 , INBWAG
            ICFORC = 0
            ICPRET = 0
            ICRECO = 0
            ICREPC = 0
            ICREPI = 0
            ICREIN = 0
            ICCKCO = 0
            ICCKPC = 0
            ICCKPI = 0
            ICCKIN = 0
            ICLINO = 0
            IADW   = IADO + ICMHLN + (JW-1)*ICMBLN
            IVNM   = INTREA(ROBSAR(IADW+NCMVNM))
            IF ( LLH2Q .AND. IVNM.EQ.NVNUMB(63) ) CYCLE
            IPAR   = NVXINV( IVNM )
            IRDFL  = INTREA(ROBSAR(IADW+NCMRDFL))
            IFLG   = INTREA(ROBSAR(IADW+NCMFLG))
            ICFORC = KBITLU(IRDFL,NDBPAF,1)
            ICPRET = KBITLU(IRDFL,NDBPACQ,2)
            ICRECO = KBITLU(IFLG,NCQECO,1)
            ICREPC = KBITLU(IFLG,NCQEPC,1)
            ICREPI = KBITLU(IFLG,NCQEPI,1)
            ICREIN = KBITLU(IFLG,NCQEIN,1)
            ICCKCO = KBITLU(IFLG,NCQKCO,1)
            ICCKPC = KBITLU(IFLG,NCQKPC,1)
            ICCKPI = KBITLU(IFLG,NCQKPI,1)
            ICCKIN = KBITLU(IFLG,NCQKIN,1)
            ICLINO = KBITLU(IFLG,NCLNIN,1)
            ICCK   = ICCKCO + ICCKPC + ICCKPI + ICCKIN
            IF ( ICLINO.EQ.1 ) IOLN = 1

!  ecriture du code final au niveau parametre
!  ------------------------------------------

            IFLAG = 0
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFCO)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPC)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPI)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFIN)
            IFLAG = 1
            IBPF  = NCQFPI
            IF ( ICFORC.EQ.1 ) THEN
              IBPF = NCQFCO
            ELSEIF ( ICLINO.EQ.1 ) THEN
              IBPF = NCQFIN
            ELSEIF ( ICREIN.EQ.1 ) THEN
              IBPF = NCQFIN
            ELSEIF ( ICCKCO.EQ.1 ) THEN
              IBPF = NCQFCO
            ELSEIF ( ICCKPI.EQ.1 ) THEN
              IBPF = NCQFPI
            ELSEIF ( ICCKIN.EQ.1 .OR. ICCKPC.EQ.1 .OR. ICCK.EQ.0 ) THEN
              IF ( ICRECO.EQ.1 ) THEN
                IBPF = NCQFCO
              ELSEIF ( ICREPI.EQ.1 ) THEN
                IBPF = NCQFPI
              ELSEIF ( ICREPC.EQ.1 ) THEN
                IF ( ICPRET.LE.1 ) THEN
                  IBPF = NCQFCO
                ELSE
                  IBPF = NCQFPI
                ENDIF
              ELSE
                IBPF = NCQFPI
              ENDIF
            ENDIF
            IFLG = KBIT1OU0(IFLG,IFLAG,IBPF)
            ROBSAR(IADW+NCMFLG) = REAINT(IFLG)
          ENDDO

!  controle coherence des codes qualite sur les composantes du vent
!  ----------------------------------------------------------------

          IF ( INBV.GT.INBU ) THEN
            DO JW=1,INBV
              IADV = IADO + ICMHLN + (IADWV(JW)-1)*ICMBLN
              IWU  = 0
              IF ( JW.LE.INBU .AND. 
     &             NINT(ZPPPV(JW)*0.1).EQ.NINT(ZPPPU(JW)*0.1) ) THEN
                IWU = JW
              ELSE
                DO JWU=1,INBU
                  IF ( NINT(ZPPPV(JW)*0.1).EQ.NINT(ZPPPU(JWU)*0.1) )
     &            IWU = JWU
                ENDDO
              ENDIF
              IF ( IWU.EQ.0 ) THEN
                IVFLG = INTREA(ROBSAR(IADV+NCMFLG))
                IVFLG = KBIT1OU0(IVFLG,0,NCQFCO)
                IVFLG = KBIT1OU0(IVFLG,0,NCQFPC)
                IVFLG = KBIT1OU0(IVFLG,0,NCQFPI)
                IVFLG = KBIT1OU0(IVFLG,1,NCQFIN)
                ROBSAR(IADV+NCMFLG) = REAINT(IVFLG)
              ENDIF
            ENDDO
          ENDIF

          DO JW=1,INBU
            IADU  = IADO + ICMHLN + (IADWU(JW)-1)*ICMBLN
            IUFLG = INTREA( ROBSAR(IADU+NCMFLG) )
            IUQF1 = KBITLU(IUFLG,NCQFCO,1)
            IUQF2 = KBITLU(IUFLG,NCQFPC,1)
            IUQF3 = KBITLU(IUFLG,NCQFPI,1)
            IUQF4 = KBITLU(IUFLG,NCQFIN,1)
            IUQFL = IUQF1*1000 + IUQF2*100 + IUQF3*10 + IUQF4
            IWV   = 0
            IF ( JW.LE.INBV .AND. 
     &           NINT(ZPPPU(JW)*0.1).EQ.NINT(ZPPPV(JW)*0.1) ) THEN
              IWV = JW
            ELSE
              DO JWV=1,INBV
                IF ( NINT(ZPPPU(JW)*0.1).EQ.NINT(ZPPPV(JWV)*0.1) )
     &          IWV = JWV
              ENDDO
            ENDIF
            IF ( IWV.NE.0 ) THEN
              IADV  = IADO + ICMHLN + (IADWV(IWV)-1)*ICMBLN
              IVFLG = INTREA(ROBSAR(IADV+NCMFLG))
              IVQF1 = KBITLU(IVFLG,NCQFCO,1)
              IVQF2 = KBITLU(IVFLG,NCQFPC,1)
              IVQF3 = KBITLU(IVFLG,NCQFPI,1)
              IVQF4 = KBITLU(IVFLG,NCQFIN,1)
              IVQFL = IVQF1*1000 + IVQF2*100 + IVQF3*10 + IVQF4
              IF ( IUQFL.EQ.IVQFL ) THEN
                CYCLE
              ELSE IF ( IUQFL.GT.IVQFL ) THEN
                IUFLG = KBIT1OU0(IUFLG,IVQF1,NCQFCO)
                IUFLG = KBIT1OU0(IUFLG,IVQF2,NCQFPC)
                IUFLG = KBIT1OU0(IUFLG,IVQF3,NCQFPI)
                IUFLG = KBIT1OU0(IUFLG,IVQF4,NCQFIN)
                ROBSAR(IADU+NCMFLG) = REAINT(IUFLG)
              ELSE IF ( IUQFL.LT.IVQFL ) THEN
                IVFLG = KBIT1OU0(IVFLG,IUQF1,NCQFCO)
                IVFLG = KBIT1OU0(IVFLG,IUQF2,NCQFPC)
                IVFLG = KBIT1OU0(IVFLG,IUQF3,NCQFPI)
                IVFLG = KBIT1OU0(IVFLG,IUQF4,NCQFIN)
                ROBSAR(IADV+NCMFLG) = REAINT(IVFLG)
              ENDIF
            ELSE
              IUFLG = KBIT1OU0(IUFLG,0,NCQFCO)
              IUFLG = KBIT1OU0(IUFLG,0,NCQFPC)
              IUFLG = KBIT1OU0(IUFLG,0,NCQFPI)
              IUFLG = KBIT1OU0(IUFLG,1,NCQFIN)
              ROBSAR(IADU+NCMFLG) = REAINT(IUFLG)
            ENDIF
          ENDDO

!  saisie des codes qualite pour les humidites specifiques
!  -------------------------------------------------------
!   si NCQFCO vaut 1 pour T et Hu, NCQFCO est mis a 1 pour q
!   sinon NCQFPI vaut 1 pour q

          DO JW=1,INBQ
            IADQ   = IADO + ICMHLN + (IADWQ(JW)-1)*ICMBLN
            IWH    = 0
            IWT    = 0
            ILEBON = 0
            IF ( JW.LE.INBH .AND. 
     &           NINT(ZPPPQ(JW)*0.1).EQ.NINT(ZPPPH(JW)*0.1) ) THEN
              IWH = JW
            ELSE
              DO JWH=1,INBH
                IF ( NINT(ZPPPQ(JW)*0.1).EQ.NINT(ZPPPH(JWH)*0.1) )
     &          IWH = JWH
              ENDDO
            ENDIF
            IF ( JW.LE.INBT .AND. 
     &           NINT(ZPPPQ(JW)*0.1).EQ.NINT(ZPPPT(JW)*0.1) ) THEN
              IWT = JW
            ELSE
              DO JWT=1,INBT
                IF ( NINT(ZPPPQ(JW)*0.1).EQ.NINT(ZPPPT(JWT)*0.1) )
     &            IWT = JWT
              ENDDO
            ENDIF
            IF ( IWH.NE.0 .AND. IWT.NE.0 ) THEN
              IADH  = IADO + ICMHLN + (IADWH(IWH)-1)*ICMBLN
              IHFLG = INTREA(ROBSAR(IADH+NCMFLG))
              IHQF  = KBITLU(IHFLG,NCQFCO,1)
              IADT  = IADO + ICMHLN + (IADWT(IWT)-1)*ICMBLN
              ITFLG = INTREA(ROBSAR(IADT+NCMFLG))
              ITQF  = KBITLU(ITFLG,NCQFCO,1)
              IF ( IHQF+ITQF.EQ.2 ) ILEBON = 1
            ENDIF
            IQFLG = INTREA( ROBSAR(IADQ+NCMFLG) ) 
            IF ( ILEBON.EQ.1 ) THEN
              IQFLG = KBIT1OU0(IQFLG,IUN  ,NCQFCO)
              IQFLG = KBIT1OU0(IQFLG,IZERO,NCQFPC)
              IQFLG = KBIT1OU0(IQFLG,IZERO,NCQFPI)
              IQFLG = KBIT1OU0(IQFLG,IZERO,NCQFIN)
            ELSE
              IQFLG = KBIT1OU0(IQFLG,IZERO,NCQFCO)
              IQFLG = KBIT1OU0(IQFLG,IZERO,NCQFPC)
              IQFLG = KBIT1OU0(IQFLG,IUN  ,NCQFPI)
              IQFLG = KBIT1OU0(IQFLG,IZERO,NCQFIN)
            ENDIF
            ROBSAR(IADQ+NCMFLG) = REAINT(IQFLG)
          ENDDO

!  statistiques sommaires sur les parametres hors liste noire
!  ----------------------------------------------------------
!  ...1 : parametres declares inutilisables (pb relief, etc ...)
!  ...2 : parametres incorrects sur le test spatial
!  ...3 : parametres incorrects vis-a-vis de l'ebauche mais rachetes par
!         le test spatial
!  ...4 : parametres incorrects vis-a-vis de l'ebauche
!  ...5 : parametres non controles spatialement

          DO JW = 1 , INBWAG
            ICFORC = 0
            ICPRET = 0
            ICRECO = 0
            ICREPC = 0
            ICREPI = 0
            ICREIN = 0
            ICCKCO = 0
            ICCKPC = 0
            ICCKPI = 0
            ICCKIN = 0
            ICLINO = 0
            IADW   = IADO + ICMHLN + (JW-1)*ICMBLN
            IVNM   = INTREA(ROBSAR(IADW+NCMVNM))
            IPAR   = NVXINV( IVNM )
            IRDFL  = INTREA(ROBSAR(IADW+NCMRDFL))
            IFLG   = INTREA(ROBSAR(IADW+NCMFLG))
            ICFORC = KBITLU(IRDFL,NDBPAF,1)
            ICPRET = KBITLU(IRDFL,NDBPACQ,2)
            ICRECO = KBITLU(IFLG,NCQECO,1)
            ICREPC = KBITLU(IFLG,NCQEPC,1)
            ICREPI = KBITLU(IFLG,NCQEPI,1)
            ICREIN = KBITLU(IFLG,NCQEIN,1)
            ICCKCO = KBITLU(IFLG,NCQKCO,1)
            ICCKPC = KBITLU(IFLG,NCQKPC,1)
            ICCKPI = KBITLU(IFLG,NCQKPI,1)
            ICCKIN = KBITLU(IFLG,NCQKIN,1)
            ICLINO = KBITLU(IFLG,NCLNIN,1)
            ICCFCO = KBITLU(IFLG,NCQFCO,1)
            ICCK   = ICCKCO + ICCKPC + ICCKPI + ICCKIN
            IF ( ICLINO.EQ.1 ) IOLN = 1
            IF ( ICLINO.NE.1 ) THEN
              IF ( ICCK.EQ.0 ) IWCQ5L(JT,IPAR) = IWCQ5L(JT,IPAR)+1
              IF ( ICCFCO.EQ.1 ) THEN
                IWCORL(JT,IPAR) = IWCORL(JT,IPAR) + 1
                IF ( ICREPI.EQ.1 )
     &             IWCQ3L(JT,IPAR) = IWCQ3L(JT,IPAR) + 1
              ELSE
                IF ( ICREIN.EQ.1 ) THEN
                  IWCQ1L(JT,IPAR) =  IWCQ1L(JT,IPAR) + 1
                ELSEIF ( ICREPI.EQ.1 ) THEN
                  IWCQ4L(JT,IPAR) =  IWCQ4L(JT,IPAR) + 1
                ELSE
                  IWCQ2L(JT,IPAR) =  IWCQ2L(JT,IPAR) + 1
                ENDIF
              ENDIF
              IWTOTL(JT,IPAR) = IWTOTL(JT,IPAR)+1
!  saisie des nombres de parametres a ne pas utiliser (liste noire)
!  ----------------------------------------------------------------
            ELSE
              IF ( IPAR.EQ.1 ) THEN
                IOLINOL(JT,1) = IOLINOL(JT,1) + 1
              ELSEIF ( IPAR.EQ.3 .OR. IPAR.EQ.4 ) THEN
                IOLINOL(JT,2) = IOLINOL(JT,2) + 1
              ELSEIF ( IPAR.EQ.2 ) THEN
                IOLINOL(JT,3) = IOLINOL(JT,3) + 1
              ELSEIF ( IPAR.EQ.6 ) THEN
                IOLINOL(JT,4) = IOLINOL(JT,4) + 1
              ELSEIF ( IPAR.EQ.5 ) THEN
                IOLINOL(JT,5) = IOLINOL(JT,5) + 1
              ELSEIF ( IPAR.EQ.7 ) THEN
                IOLINOL(JT,6) = IOLINOL(JT,6) + 1
              ELSE
                IOLINOL(JT,7) = IOLINOL(JT,7) + 1
              ENDIF
            ENDIF
          ENDDO
          IOBSLNL(JT) = IOBSLNL(JT) + IOLN
        ENDDO
      ENDDO

      IDIM=JPNOTP*(JPNVX+1)
      CALL CASND1(IWCORL,IWCORG,IDIM,1)
      CALL CASND1(IWTOTL,IWTOTG,IDIM,2)
      CALL CASND1(IWCQ1L,IWCQ1G,IDIM,3)
      CALL CASND1(IWCQ2L,IWCQ2G,IDIM,4)
      CALL CASND1(IWCQ3L,IWCQ3G,IDIM,5)
      CALL CASND1(IWCQ4L,IWCQ4G,IDIM,6)
      CALL CASND1(IWCQ5L,IWCQ5G,IDIM,7)
      CALL CASND1(IOBSLNL,IOBSLNG,JPNOTP,8)
      IDIM=JPNOTP*7
      CALL CASND1(IOLINOL,IOLINOG,IDIM,9)

      IF (MYPROC.EQ.1) THEN

      DO JT = 1 , JPNOTP

        DO J1 = 0 , JPNVX
          IF ( IWTOTG(JT,J1).NE.0 ) THEN
            ZWTOT(JT,J1)  = 100.0
            ZWCOR(JT,J1)  = 100.0 * REAL( IWCORG(JT,J1) ) /
     &                         REAL( IWTOTG(JT,J1) )
            ZWINC1(JT,J1) = 100.0 * REAL( IWCQ1G(JT,J1) ) /
     &                         REAL( IWTOTG(JT,J1) )
            ZWINC2(JT,J1) = 100.0 * REAL( IWCQ2G(JT,J1) ) /
     &                         REAL( IWTOTG(JT,J1) )
            ZWINC4(JT,J1) = 100.0 * REAL( IWCQ4G(JT,J1) ) /
     &                         REAL( IWTOTG(JT,J1) )
            ZWINC5(JT,J1) = 100.0 * REAL( IWCQ5G(JT,J1) ) /
     &                         REAL( IWTOTG(JT,J1) )
            IF ( IWCQ3G(JT,J1)+IWCQ4G(JT,J1).GT.0 )
     &       ZWINC3(JT,J1) = 100.0 * REAL( IWCQ3G(JT,J1) ) /
     &                         REAL( IWCQ3G(JT,J1)+IWCQ4G(JT,J1) )
          ENDIF
        ENDDO

        DO J1 = 0 , JPNVX
          ITOTW(J1)  = ITOTW(J1) + IWTOTG(JT,J1)
          ICORW(J1)  = ICORW(J1) + IWCORG(JT,J1)
          IINCW1(J1) = IINCW1(J1) + IWCQ1G(JT,J1)
          IINCW2(J1) = IINCW2(J1) + IWCQ2G(JT,J1)
          IINCW3(J1) = IINCW3(J1) + IWCQ3G(JT,J1)
          IINCW4(J1) = IINCW4(J1) + IWCQ4G(JT,J1)
          IINCW5(J1) = IINCW5(J1) + IWCQ5G(JT,J1)
        ENDDO
      ENDDO
      DO J1 = 0 , JPNVX
        IF ( ITOTW(J1).NE.0 ) THEN
          ZTOTW(J1)  = 100.0
          ZCORW(J1)  = 100.0 * REAL(ICORW(J1)) / REAL(ITOTW(J1))
          ZINCW1(J1) = 100.0 * REAL(IINCW1(J1)) / REAL(ITOTW(J1))
          ZINCW2(J1) = 100.0 * REAL(IINCW2(J1)) / REAL(ITOTW(J1))
          IF ( IINCW3(J1)+IINCW4(J1).GT.0 )
     &          ZINCW3(J1) = 100.0 * REAL(IINCW3(J1)) /
     &                          REAL( IINCW3(J1) + IINCW4(J1) )
          ZINCW4(J1) = 100.0 * REAL(IINCW4(J1)) / REAL(ITOTW(J1))
          ZINCW5(J1) = 100.0 * REAL(IINCW5(J1)) / REAL(ITOTW(J1))
        ENDIF
      ENDDO
      DO J1=1,JPNOTP
        DO J2 = 1 , 7
          IF (IOLINOG(J1,J2).NE.0)
     &       WRITE (CLLINO(J1,J2),'(I9)') IOLINOG(J1,J2)
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!  - 2 -  Impressions
!         -----------

        WRITE (NULOUT,301)
        DO J1 = 0 , JPNVX
          WRITE (NULOUT,302) CLONE(J1),
     &                       (IWTOTG(JT,J1),ZWTOT(JT,J1),JT = 1,7),
     &                       ITOTW(J1),ZTOTW(J1)
          WRITE (NULOUT,304) (IWCQ1G(JT,J1),ZWINC1(JT,J1),JT = 1,7),
     &                       IINCW1(J1),ZINCW1(J1)
          WRITE (NULOUT,310) (IWCQ4G(JT,J1),ZWINC4(JT,J1),JT = 1,7),
     &                       IINCW4(J1),ZINCW4(J1)
          WRITE (NULOUT,305) (IWCQ2G(JT,J1),ZWINC2(JT,J1),JT = 1,7),
     &                       IINCW2(J1),ZINCW2(J1)
          WRITE (NULOUT,303) (IWCORG(JT,J1),ZWCOR(JT,J1),JT = 1,7),
     &                       ICORW(J1),ZCORW(J1)
          WRITE (NULOUT,309) (IWCQ3G(JT,J1),ZWINC3(JT,J1),JT = 1,7),
     &                       IINCW3(J1),ZINCW3(J1)
          WRITE (NULOUT,311) (IWCQ5G(JT,J1),ZWINC5(JT,J1),JT = 1,7),
     &                       IINCW5(J1),ZINCW5(J1)
          IF ( J1.NE.JPNVX ) WRITE (NULOUT,306)
        ENDDO

        WRITE (NULOUT,307) ((CLLINO(JT,JW),JT = 1,7),JW = 1,7)
        WRITE (NULOUT,308) (IOBSLNG(JT),JT = 1,7)

      ENDIF

!--------------------------------------------------------------------
!  - 3 -  Formats
!         -------

 301  FORMAT(/,'  **********************************************',
     &       '******************',/,'  *  Statistiques sur les ob',
     &       'servations rejetees  ( s/p CANTIK )  *',/,'  ******',
     &       '***************************************************',
     &       '*******',/,'                   SYNOP        AIREP',
     &       '        SATOB        DRIBU         TEMP        PILO',
     &       'T        SATEM        total ',/)
 302  FORMAT(A14,7(I7,F6.1),I8,F6.1,'       total')
 303  FORMAT(14X,7(I7,F6.1),I8,F6.1,'    corrects')
 304  FORMAT(14X,7(I7,F6.1),I8,F6.1,' non utilis.')
 305  FORMAT(14X,7(I7,F6.1),I8,F6.1,' loc. incor.')
 309  FORMAT(14X,7(I7,F6.1),I8,F6.1,'   rachetees')
 310  FORMAT(14X,7(I7,F6.1),I8,F6.1,' eba. incor.')
 311  FORMAT(14X,7(I7,F6.1),I8,F6.1,' no control.')
 306  FORMAT(1X,130('-'))
 307  FORMAT(//,' LISTE NOIRE       SYNOP        AIREP  ',
     &       '      SATOB        DRIBU         TEMP        PILOT ',
     &       '       SATEM ',/' geopotentiel ',7(A9,4X),/,
     &       ' vent         ',7(A9,4X),/,' temperature  ',7(A9,4X),/,
     &       ' humidite     ',7(A9,4X),/,' epaisseur    ',7(A9,4X),/,
     &       ' SST          ',7(A9,4X),/,' autres       ',7(A9,4X))
 308  FORMAT(/,' stations     ',7(I9,4X),//)

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANTIK
