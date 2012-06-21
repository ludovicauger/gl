SUBROUTINE CANTIK
!-----------------------------------------------------------------------
!  CANTIK : Statistiques sommaires a l'issue du controle de qualite
!  ------   des observations

!  auteur        : Ph.Caille 05/92
!  modifications : Ph.Caille 03/96  passage du CMAFOC au CMAFOC
!-----------------------------------------------------------------------
!  Sequence d'appel     : CALL CANTIK
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------
!-----------------------------------------------------------------------
#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP
USE PARCMA   , ONLY : JPMXVAR
USE QAPAVU   , ONLY : JPNVX
USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV   ,NCMTLA   ,NCMSTD
USE YOMCMBDY , ONLY : NCMVNM   ,NCMRDFL  ,NCMFLG   ,NCMPPP
USE YOMCOCTP , ONLY : NSYNOP   ,NTEMP
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
USE YOMLUN   , ONLY : NULOUT
USE QAKEKI   , ONLY : NDBPAF   ,NDBPACQ  ,NCQFCO   ,NCQFPC   ,&
            &NCQFPI   ,NCQFIN   ,NCQECO   ,NCQEPC   ,NCQEPI   ,&
            &NCQEIN   ,NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN   ,&
            &NCLNIN
USE QAVARA   , ONLY : NVXINV
USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
USE YOMANCS  , ONLY : RMDI
USE YOMMP    , ONLY : MYPROC
USE QACTEX   , ONLY : LAERH2Q

IMPLICIT NONE

LOGICAL   LLH2Q
CHARACTER CLONE(0:JPNVX)*14,CLLINO(JPNOTP,7)*9
INTEGER_M ::   IWTOTL(JPNOTP,0:JPNVX), IWCORL(JPNOTP,0:JPNVX)
INTEGER_M ::   IWCQ1L(JPNOTP,0:JPNVX), IWCQ2L(JPNOTP,0:JPNVX)
INTEGER_M ::   IWCQ3L(JPNOTP,0:JPNVX), IWCQ4L(JPNOTP,0:JPNVX)
INTEGER_M ::   IWCQ5L(JPNOTP,0:JPNVX)
INTEGER_M ::   IWTOTG(JPNOTP,0:JPNVX), IWCORG(JPNOTP,0:JPNVX)
INTEGER_M ::   IWCQ1G(JPNOTP,0:JPNVX), IWCQ2G(JPNOTP,0:JPNVX)
INTEGER_M ::   IWCQ3G(JPNOTP,0:JPNVX), IWCQ4G(JPNOTP,0:JPNVX)
INTEGER_M ::   IWCQ5G(JPNOTP,0:JPNVX)
INTEGER_M ::   IOBSLNL(JPNOTP), IOBSLNG(JPNOTP)
INTEGER_M ::   IOLINOL(JPNOTP,7), IOLINOG(JPNOTP,7)
INTEGER_M ::   ITOTW(0:JPNVX),  ICORW(0:JPNVX)
INTEGER_M ::   IINCW1(0:JPNVX), IINCW2(0:JPNVX), IINCW3(0:JPNVX)
INTEGER_M ::   IINCW4(0:JPNVX), IINCW5(0:JPNVX)
INTEGER_M ::   IADWH(500),IADWQ(500),IADWT(500),IADWU(500),IADWV(500)
REAL_B ::      ZPPPH(500),ZPPPQ(500),ZPPPT(500),ZPPPU(500),ZPPPV(500)
REAL_B ::      ZWTOT(JPNOTP,0:JPNVX),  ZWCOR(JPNOTP,0:JPNVX)
REAL_B ::      ZWINC1(JPNOTP,0:JPNVX), ZWINC2(JPNOTP,0:JPNVX)
REAL_B ::      ZWINC3(JPNOTP,0:JPNVX), ZWINC4(JPNOTP,0:JPNVX)
REAL_B ::      ZWINC5(JPNOTP,0:JPNVX)
REAL_B ::      ZTOTW(0:JPNVX),  ZCORW(0:JPNVX)
REAL_B ::      ZINCW1(0:JPNVX), ZINCW2(0:JPNVX), ZINCW3(0:JPNVX)
REAL_B ::      ZINCW4(0:JPNVX), ZINCW5(0:JPNVX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADH, IADO, IADQ, IADT, IADU, IADV, IADW,&
             &IBPF, ICCFCO, ICCK, ICCKCO, ICCKIN, ICCKPC, &
             &ICCKPI, ICFORC, ICLINO, ICMBLN, ICMHLN, ICPRET, &
             &ICRECO, ICREIN, ICREPC, ICREPI, IDIM, IFLAG, &
             &IFLG, IHALO, IHFLG, IHQF, ILEBON, INBH, INBQ, &
             &INBT, INBU, INBV, INBWAG, IOLN, IPAR, IQFLG, &
             &IRDFL, ISTD, ITFLG, ITQF, IUFLG, IUN, IUQF1, &
             &IUQF2, IUQF3, IUQF4, IUQFL, IVFLG, IVNM, &
             &IVQF1, IVQF2, IVQF3, IVQF4, IVQFL, IWH, IWT, &
             &IWU, IWV, IZERO, J1, J2, JO, JT, JW, JWH, &
             &JWT, JWU, JWV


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
ZWTOT   = _ZERO_
ZWCOR   = _ZERO_
ZWINC1  = _ZERO_
ZWINC2  = _ZERO_
ZWINC3  = _ZERO_
ZWINC4  = _ZERO_
ZWINC5  = _ZERO_
IOLINOL = 0
CLLINO  = '         '
ITOTW   = 0
ICORW   = 0
IINCW1  = 0
IINCW2  = 0
IINCW3  = 0
IINCW4  = 0
IINCW5  = 0
ZTOTW   = _ZERO_
ZCORW   = _ZERO_
ZINCW1  = _ZERO_
ZINCW2  = _ZERO_
ZINCW3  = _ZERO_
ZINCW4  = _ZERO_
ZINCW5  = _ZERO_
IZERO   = 0
IUN     = 1

!-----------------------------------------------------------------------
!  - 1 -  Ecriture du flag "code final" au niveau parametre
!         et calculs divers
!         -------------------------------------------------

DO JT = 1 , JPNOTP
  LLH2Q = .FALSE.
  IF ( MNBOTP(JT) == 0 ) CYCLE
  IF ( ( JT == NSYNOP .OR. JT == NTEMP ) .AND. LAERH2Q ) LLH2Q = .TRUE.
  DO JO = 1 , MNBOTP(JT)
    IADO   = MOBPNT( MPROTP(JT) + JO )

    IF ( LELAM .AND. ROBSAR(IADO+NCMTLA) == RMDI ) CYCLE

! Retrait des obs appartenant au halo dans le cas distribue
! sur plusieurs processeurs.
    IF (LMESSP.AND.(NPROC > 1)) THEN
      ISTD = INTREA(ROBSAR(IADO+NCMSTD))
      IHALO = KBITLU(ISTD,9,1)
      IF (IHALO == 1) CYCLE
    ENDIF

    ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
    ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
    INBWAG = INTREA(ROBSAR(IADO+NCMNLV))
    IOLN   = 0

!  saisie d'informations utilisees lors du controle de coherence des codes
!  des humidites specifiques des SYNOPs et des TEMPs et des couples de
!  composantes du vent

    IADWH  = 0
    IADWQ  = 0
    IADWT  = 0
    IADWU  = 0
    IADWV  = 0
    ZPPPH  = _ZERO_
    ZPPPQ  = _ZERO_
    ZPPPT  = _ZERO_
    ZPPPU  = _ZERO_
    ZPPPV  = _ZERO_
    INBH   = 0
    INBQ   = 0
    INBT   = 0
    INBU   = 0
    INBV   = 0
    DO JW = 1 , INBWAG
      IADW = IADO + ICMHLN + (JW-1)*ICMBLN
      IVNM = INTREA(ROBSAR(IADW+NCMVNM))
      IF ( IVNM == NVNUMB(5) .OR. IVNM == NVNUMB(7) ) THEN
        INBH        = INBH + 1
        IADWH(INBH) = JW
        ZPPPH(INBH) = ROBSAR(IADW+NCMPPP)
      ELSEIF ( IVNM == NVNUMB(63) ) THEN
        INBQ        = INBQ + 1
        IADWQ(INBQ) = JW
        ZPPPQ(INBQ) = ROBSAR(IADW+NCMPPP)
      ELSEIF ( IVNM == NVNUMB(8) .OR. IVNM == NVNUMB(10) ) THEN
        INBT        = INBT + 1
        IADWT(INBT) = JW
        ZPPPT(INBT) = ROBSAR(IADW+NCMPPP)
      ELSEIF ( IVNM == NVNUMB(1) .OR. IVNM == NVNUMB(56) ) THEN
        INBU        = INBU + 1
        IADWU(INBU) = JW
        ZPPPU(INBU) = ROBSAR(IADW+NCMPPP)
      ELSEIF ( IVNM == NVNUMB(2) .OR. IVNM == NVNUMB(57) ) THEN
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
      IF ( LLH2Q .AND. IVNM == NVNUMB(63) ) CYCLE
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
      IF ( ICLINO == 1 ) IOLN = 1

!  ecriture du code final au niveau parametre
!  ------------------------------------------

      IFLAG = 0
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFCO)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPC)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPI)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFIN)
      IFLAG = 1
      IBPF  = NCQFPI
      IF ( ICFORC == 1 ) THEN
        IBPF = NCQFCO
      ELSEIF ( ICLINO == 1 ) THEN
        IBPF = NCQFIN
      ELSEIF ( ICREIN == 1 ) THEN
        IBPF = NCQFIN
      ELSEIF ( ICCKCO == 1 ) THEN
        IBPF = NCQFCO
      ELSEIF ( ICCKPI == 1 ) THEN
        IBPF = NCQFPI
      ELSEIF ( ICCKIN == 1.OR. ICCKPC == 1.OR. ICCK == 0 ) THEN
        IF ( ICRECO == 1 ) THEN
          IBPF = NCQFCO
        ELSEIF ( ICREPI == 1 ) THEN
          IBPF = NCQFPI
        ELSEIF ( ICREPC == 1 ) THEN
          IF ( ICPRET <= 1 ) THEN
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

    IF ( INBV > INBU ) THEN
      DO JW=1,INBV
        IADV = IADO + ICMHLN + (IADWV(JW)-1)*ICMBLN
        IWU  = 0
        IF ( JW <= INBU .AND.&
         &NINT(ZPPPV(JW)*0.1_JPRB) == NINT(ZPPPU(JW)*0.1_JPRB) ) THEN
          IWU = JW
        ELSE
          DO JWU=1,INBU
            IF ( NINT(ZPPPV(JW)*0.1_JPRB) == NINT(ZPPPU(JWU)*0.1_JPRB) )&
             &IWU = JWU
          ENDDO
        ENDIF
        IF ( IWU == 0 ) THEN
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
      IF ( JW <= INBV .AND.&
       &NINT(ZPPPU(JW)*0.1_JPRB) == NINT(ZPPPV(JW)*0.1_JPRB) ) THEN
        IWV = JW
      ELSE
        DO JWV=1,INBV
          IF ( NINT(ZPPPU(JW)*0.1_JPRB) == NINT(ZPPPV(JWV)*0.1_JPRB) )&
           &IWV = JWV
        ENDDO
      ENDIF
      IF ( IWV /= 0 ) THEN
        IADV  = IADO + ICMHLN + (IADWV(IWV)-1)*ICMBLN
        IVFLG = INTREA(ROBSAR(IADV+NCMFLG))
        IVQF1 = KBITLU(IVFLG,NCQFCO,1)
        IVQF2 = KBITLU(IVFLG,NCQFPC,1)
        IVQF3 = KBITLU(IVFLG,NCQFPI,1)
        IVQF4 = KBITLU(IVFLG,NCQFIN,1)
        IVQFL = IVQF1*1000 + IVQF2*100 + IVQF3*10 + IVQF4
        IF ( IUQFL == IVQFL ) THEN
          CYCLE
        ELSEIF ( IUQFL > IVQFL ) THEN
          IUFLG = KBIT1OU0(IUFLG,IVQF1,NCQFCO)
          IUFLG = KBIT1OU0(IUFLG,IVQF2,NCQFPC)
          IUFLG = KBIT1OU0(IUFLG,IVQF3,NCQFPI)
          IUFLG = KBIT1OU0(IUFLG,IVQF4,NCQFIN)
          ROBSAR(IADU+NCMFLG) = REAINT(IUFLG)
        ELSEIF ( IUQFL < IVQFL ) THEN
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
      IF ( JW <= INBH .AND.&
       &NINT(ZPPPQ(JW)*0.1_JPRB) == NINT(ZPPPH(JW)*0.1_JPRB) ) THEN
        IWH = JW
      ELSE
        DO JWH=1,INBH
          IF ( NINT(ZPPPQ(JW)*0.1_JPRB) == NINT(ZPPPH(JWH)*0.1_JPRB) )&
           &IWH = JWH
        ENDDO
      ENDIF
      IF ( JW <= INBT .AND.&
       &NINT(ZPPPQ(JW)*0.1_JPRB) == NINT(ZPPPT(JW)*0.1_JPRB) ) THEN
        IWT = JW
      ELSE
        DO JWT=1,INBT
          IF ( NINT(ZPPPQ(JW)*0.1_JPRB) == NINT(ZPPPT(JWT)*0.1_JPRB) )&
           &IWT = JWT
        ENDDO
      ENDIF
      IF ( IWH /= 0.AND. IWT /= 0 ) THEN
        IADH  = IADO + ICMHLN + (IADWH(IWH)-1)*ICMBLN
        IHFLG = INTREA(ROBSAR(IADH+NCMFLG))
        IHQF  = KBITLU(IHFLG,NCQFCO,1)
        IADT  = IADO + ICMHLN + (IADWT(IWT)-1)*ICMBLN
        ITFLG = INTREA(ROBSAR(IADT+NCMFLG))
        ITQF  = KBITLU(ITFLG,NCQFCO,1)
        IF ( IHQF+ITQF == 2 ) ILEBON = 1
      ENDIF
      IQFLG = INTREA( ROBSAR(IADQ+NCMFLG) )
      IF ( ILEBON == 1 ) THEN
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
      IF ( ICLINO == 1 ) IOLN = 1
      IF ( ICLINO /= 1 ) THEN
        IF ( ICCK == 0 ) IWCQ5L(JT,IPAR) = IWCQ5L(JT,IPAR)+1
        IF ( ICCFCO == 1 ) THEN
          IWCORL(JT,IPAR) = IWCORL(JT,IPAR) + 1
          IF ( ICREPI == 1 )IWCQ3L(JT,IPAR) = IWCQ3L(JT,IPAR) + 1
        ELSE
          IF ( ICREIN == 1 ) THEN
            IWCQ1L(JT,IPAR) =  IWCQ1L(JT,IPAR) + 1
          ELSEIF ( ICREPI == 1 ) THEN
            IWCQ4L(JT,IPAR) =  IWCQ4L(JT,IPAR) + 1
          ELSE
            IWCQ2L(JT,IPAR) =  IWCQ2L(JT,IPAR) + 1
          ENDIF
        ENDIF
        IWTOTL(JT,IPAR) = IWTOTL(JT,IPAR)+1
!  saisie des nombres de parametres a ne pas utiliser (liste noire)
!  ----------------------------------------------------------------
      ELSE
        IF ( IPAR == 1 ) THEN
          IOLINOL(JT,1) = IOLINOL(JT,1) + 1
        ELSEIF ( IPAR == 3.OR. IPAR == 4 ) THEN
          IOLINOL(JT,2) = IOLINOL(JT,2) + 1
        ELSEIF ( IPAR == 2 ) THEN
          IOLINOL(JT,3) = IOLINOL(JT,3) + 1
        ELSEIF ( IPAR == 6 ) THEN
          IOLINOL(JT,4) = IOLINOL(JT,4) + 1
        ELSEIF ( IPAR == 5 ) THEN
          IOLINOL(JT,5) = IOLINOL(JT,5) + 1
        ELSEIF ( IPAR == 7 ) THEN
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

IF (MYPROC == 1) THEN

  DO JT = 1 , JPNOTP

    DO J1 = 0 , JPNVX
      IF ( IWTOTG(JT,J1) /= 0 ) THEN
        ZWTOT(JT,J1)  = 100.0_JPRB
        ZWCOR(JT,J1)  = 100.0_JPRB * REAL( IWCORG(JT,J1) ,JPRB) /&
         &REAL( IWTOTG(JT,J1) ,JPRB)
        ZWINC1(JT,J1) = 100.0_JPRB * REAL( IWCQ1G(JT,J1) ,JPRB) /&
         &REAL( IWTOTG(JT,J1) ,JPRB)
        ZWINC2(JT,J1) = 100.0_JPRB * REAL( IWCQ2G(JT,J1) ,JPRB) /&
         &REAL( IWTOTG(JT,J1) ,JPRB)
        ZWINC4(JT,J1) = 100.0_JPRB * REAL( IWCQ4G(JT,J1) ,JPRB) /&
         &REAL( IWTOTG(JT,J1) ,JPRB)
        ZWINC5(JT,J1) = 100.0_JPRB * REAL( IWCQ5G(JT,J1) ,JPRB) /&
         &REAL( IWTOTG(JT,J1) ,JPRB)
        IF ( IWCQ3G(JT,J1)+IWCQ4G(JT,J1) > 0 )&
         &ZWINC3(JT,J1) = 100.0_JPRB * REAL( IWCQ3G(JT,J1) ,JPRB) /&
         &REAL( IWCQ3G(JT,J1)+IWCQ4G(JT,J1) ,JPRB)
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
    IF ( ITOTW(J1) /= 0 ) THEN
      ZTOTW(J1)  = 100.0_JPRB
      ZCORW(J1)  = 100.0_JPRB * REAL(ICORW(J1),JPRB) / REAL(ITOTW(J1),JPRB)
      ZINCW1(J1) = 100.0_JPRB * REAL(IINCW1(J1),JPRB) / REAL(ITOTW(J1),JPRB)
      ZINCW2(J1) = 100.0_JPRB * REAL(IINCW2(J1),JPRB) / REAL(ITOTW(J1),JPRB)
      IF ( IINCW3(J1)+IINCW4(J1) > 0 )&
       &ZINCW3(J1) = 100.0_JPRB * REAL(IINCW3(J1),JPRB) /&
       &REAL( IINCW3(J1) + IINCW4(J1) ,JPRB)
      ZINCW4(J1) = 100.0_JPRB * REAL(IINCW4(J1),JPRB) / REAL(ITOTW(J1),JPRB)
      ZINCW5(J1) = 100.0_JPRB * REAL(IINCW5(J1),JPRB) / REAL(ITOTW(J1),JPRB)
    ENDIF
  ENDDO
  DO J1=1,JPNOTP
    DO J2 = 1 , 7
      IF (IOLINOG(J1,J2) /= 0)WRITE (CLLINO(J1,J2),'(I9)') IOLINOG(J1,J2)
    ENDDO
  ENDDO

!-----------------------------------------------------------------------
!  - 2 -  Impressions
!         -----------

  WRITE (NULOUT,301)
  DO J1 = 0 , JPNVX
    WRITE (NULOUT,302) CLONE(J1),&
     &(IWTOTG(JT,J1),ZWTOT(JT,J1),JT = 1,7),&
     &ITOTW(J1),ZTOTW(J1)
    WRITE (NULOUT,304) (IWCQ1G(JT,J1),ZWINC1(JT,J1),JT = 1,7),&
     &IINCW1(J1),ZINCW1(J1)
    WRITE (NULOUT,310) (IWCQ4G(JT,J1),ZWINC4(JT,J1),JT = 1,7),&
     &IINCW4(J1),ZINCW4(J1)
    WRITE (NULOUT,305) (IWCQ2G(JT,J1),ZWINC2(JT,J1),JT = 1,7),&
     &IINCW2(J1),ZINCW2(J1)
    WRITE (NULOUT,303) (IWCORG(JT,J1),ZWCOR(JT,J1),JT = 1,7),&
     &ICORW(J1),ZCORW(J1)
    WRITE (NULOUT,309) (IWCQ3G(JT,J1),ZWINC3(JT,J1),JT = 1,7),&
     &IINCW3(J1),ZINCW3(J1)
    WRITE (NULOUT,311) (IWCQ5G(JT,J1),ZWINC5(JT,J1),JT = 1,7),&
     &IINCW5(J1),ZINCW5(J1)
    IF ( J1 /= JPNVX ) WRITE (NULOUT,306)
  ENDDO

  WRITE (NULOUT,307) ((CLLINO(JT,JW),JT = 1,7),JW = 1,7)
  WRITE (NULOUT,308) (IOBSLNG(JT),JT = 1,7)

ENDIF

!--------------------------------------------------------------------
!  - 3 -  Formats
!         -------

301 FORMAT(/,'  **********************************************',&
       &'******************',/,'  *  Statistiques sur les ob',&
       &'servations rejetees  ( s/p CANTIK )  *',/,'  ******',&
       &'***************************************************',&
       &'*******',/,'                   SYNOP        AIREP',&
       &'        SATOB        DRIBU         TEMP        PILO',&
       &'T        SATEM        total ',/)
302 FORMAT(A14,7(I7,F6.1),I8,F6.1,'       total')
303 FORMAT(14X,7(I7,F6.1),I8,F6.1,'    corrects')
304 FORMAT(14X,7(I7,F6.1),I8,F6.1,' non utilis.')
305 FORMAT(14X,7(I7,F6.1),I8,F6.1,' loc. incor.')
309 FORMAT(14X,7(I7,F6.1),I8,F6.1,'   rachetees')
310 FORMAT(14X,7(I7,F6.1),I8,F6.1,' eba. incor.')
311 FORMAT(14X,7(I7,F6.1),I8,F6.1,' no control.')
306 FORMAT(1X,130('-'))
307 FORMAT(//,' LISTE NOIRE       SYNOP        AIREP  ',&
       &'      SATOB        DRIBU         TEMP        PILOT ',&
       &'       SATEM ',/' geopotentiel ',7(A9,4X),/,&
       &' vent         ',7(A9,4X),/,' temperature  ',7(A9,4X),/,&
       &' humidite     ',7(A9,4X),/,' epaisseur    ',7(A9,4X),/,&
       &' SST          ',7(A9,4X),/,' autres       ',7(A9,4X))
308 FORMAT(/,' stations     ',7(I9,4X),//)

!--------------------------------------------------------------------
RETURN
END SUBROUTINE CANTIK
