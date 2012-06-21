      SUBROUTINE CANTIK
!-----------------------------------------------------------------------
!  DK CANTIK : Statistiques sommaires a l'issue du controle de qualite
!  ---------   des observations
!  auteur        : Ph.Caille 05/92
!  modifications : Ph.Caille 03/96  passage du CMAFOC au CMAFOC
!-----------------------------------------------------------------------
!  Sequence d'appel     : CALL CANTIK
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------
!  COMMON utilises      :
!  ---------------       
!-----------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE QAPAVU   , ONLY : JPNVX
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV   ,NCMTLA
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMRDFL  ,NCMFLG
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMLUN   , ONLY : NULOUT
      USE QAKEKI   , ONLY : NDBPAF   ,NDBPACQ  ,NCQFCO   ,NCQFPC   ,
     &            NCQFPI   ,NCQFIN   ,NCQECO   ,NCQEPC   ,NCQEPI   ,
     &            NCQEIN   ,NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN   ,
     &            NCLNIN
      USE QAVARA   , ONLY : NVXINV
      USE YOMCT0   , ONLY : LELAM
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT LOGICAL (L)


      CHARACTER CLONE(0:JPNVX)*14,CLLINO(JPNOTP,7)*9
      INTEGER   IWTOT(JPNOTP,0:JPNVX), IWCOR(JPNOTP,0:JPNVX)
      INTEGER   IWCQ1(JPNOTP,0:JPNVX), IWCQ2(JPNOTP,0:JPNVX)
      INTEGER   IWCQ3(JPNOTP,0:JPNVX), IWCQ4(JPNOTP,0:JPNVX)
      INTEGER   IWCQ5(JPNOTP,0:JPNVX)
      INTEGER   IOLINO(JPNOTP,7), IOBSLN(JPNOTP)
      INTEGER   ITOTW(0:JPNVX),  ICORW(0:JPNVX)
      INTEGER   IINCW1(0:JPNVX), IINCW2(0:JPNVX), IINCW3(0:JPNVX)
      INTEGER   IINCW4(0:JPNVX), IINCW5(0:JPNVX)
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

      IOBSLN = 0
      IWTOT  = 0
      IWCOR  = 0
      IWCQ1  = 0
      IWCQ2  = 0
      IWCQ3  = 0
      IWCQ4  = 0
      IWCQ5  = 0
      ZWTOT  = 0.
      ZWCOR  = 0.
      ZWINC1 = 0.
      ZWINC2 = 0.
      ZWINC3 = 0.
      ZWINC4 = 0.
      ZWINC5 = 0.
      IOLINO = 0
      CLLINO = '         '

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

!-----------------------------------------------------------------------
!  - 1 -  Ecriture du flag "code final" au niveau parametre
!         et calculs divers
!         -------------------------------------------------


      DO JT = 1 , JPNOTP
        IF ( MNBOTP(JT).EQ.0 ) GOTO 105

        DO JO = 1 , MNBOTP(JT)
          IADO   = MOBPNT( MPROTP(JT) + JO )
          IF ( LELAM .AND. ROBSAR(IADO+NCMTLA).EQ.RMDI ) GOTO 102
          ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
          ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
          INBWAG = INTREA(ROBSAR(IADO+NCMNLV))
          IOLN   = 0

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

!  statistiques sommaires sur les parametres hors liste noire
!  ----------------------------------------------------------
!  ...1 : parametres declares inutilisables (pb relief, etc ...)
!  ...2 : parametres incorrects sur le test spatial
!  ...3 : parametres incorrects vis-a-vis de l'ebauche mais rachetes par 
!         le test spatial
!  ...4 : parametres incorrects vis-a-vis de l'ebauche
!  ...5 : parametres non controles spatialement

            IF ( ICLINO.NE.1 ) THEN
              IF ( ICCK.EQ.0 ) IWCQ5(JT,IPAR) = IWCQ5(JT,IPAR)+1

              IF ( IBPF.EQ.NCQFCO ) THEN
                IWCOR(JT,IPAR) = IWCOR(JT,IPAR) + 1
                IF ( ICREPI.EQ.1 ) 
     &           IWCQ3(JT,IPAR) = IWCQ3(JT,IPAR) + 1
              ELSE
                IF ( ICREIN.EQ.1 ) THEN
                  IWCQ1(JT,IPAR) =  IWCQ1(JT,IPAR) + 1
                ELSEIF ( ICREPI.EQ.1 ) THEN
                  IWCQ4(JT,IPAR) =  IWCQ4(JT,IPAR) + 1
                ELSE
                  IWCQ2(JT,IPAR) =  IWCQ2(JT,IPAR) + 1
                ENDIF
              ENDIF

              IWTOT(JT,IPAR) = IWTOT(JT,IPAR)+1

!  saisie des nombres de parametres a ne pas utiliser (liste noire)
!  ----------------------------------------------------------------

            ELSE

              IF ( IPAR.EQ.1 ) THEN
                IOLINO(JT,1) = IOLINO(JT,1) + 1
              ELSEIF ( IPAR.EQ.3 .OR. IPAR.EQ.4 ) THEN
                IOLINO(JT,2) = IOLINO(JT,2) + 1
              ELSEIF ( IPAR.EQ.2 ) THEN
                IOLINO(JT,3) = IOLINO(JT,3) + 1
              ELSEIF ( IPAR.EQ.6 ) THEN
                IOLINO(JT,4) = IOLINO(JT,4) + 1
              ELSEIF ( IPAR.EQ.5 ) THEN
                IOLINO(JT,5) = IOLINO(JT,5) + 1
              ELSEIF ( IPAR.EQ.7 ) THEN
                IOLINO(JT,6) = IOLINO(JT,6) + 1
              ELSE
                IOLINO(JT,7) = IOLINO(JT,7) + 1
              ENDIF

            ENDIF

          ENDDO

          IOBSLN(JT) = IOBSLN(JT) + IOLN
  102     continue
        ENDDO

        DO J1 = 0 , JPNVX
          IF ( IWTOT(JT,J1).NE.0 ) THEN
            ZWTOT(JT,J1)  = 100.0
            ZWCOR(JT,J1)  = 100.0 * REAL( IWCOR(JT,J1) ) /
     &       REAL( IWTOT(JT,J1) )
            ZWINC1(JT,J1) = 100.0 * REAL( IWCQ1(JT,J1) ) /
     &       REAL( IWTOT(JT,J1) )
            ZWINC2(JT,J1) = 100.0 * REAL( IWCQ2(JT,J1) ) /
     &       REAL( IWTOT(JT,J1) )
            ZWINC4(JT,J1) = 100.0 * REAL( IWCQ4(JT,J1) ) /
     &       REAL( IWTOT(JT,J1) )
            ZWINC5(JT,J1) = 100.0 * REAL( IWCQ5(JT,J1) ) /
     &       REAL( IWTOT(JT,J1) )
            IF ( IWCQ3(JT,J1)+IWCQ4(JT,J1).GT.0 )
     &       ZWINC3(JT,J1) = 100.0 * REAL( IWCQ3(JT,J1) ) /
     &       REAL( IWCQ3(JT,J1)+IWCQ4(JT,J1) )
          ENDIF
        ENDDO

        DO J1 = 0 , JPNVX
          ITOTW(J1)  = ITOTW(J1) + IWTOT(JT,J1)
          ICORW(J1)  = ICORW(J1) + IWCOR(JT,J1)
          IINCW1(J1) = IINCW1(J1) + IWCQ1(JT,J1)
          IINCW2(J1) = IINCW2(J1) + IWCQ2(JT,J1)
          IINCW3(J1) = IINCW3(J1) + IWCQ3(JT,J1)
          IINCW4(J1) = IINCW4(J1) + IWCQ4(JT,J1)
          IINCW5(J1) = IINCW5(J1) + IWCQ5(JT,J1)
        ENDDO

  105   continue
      ENDDO

      DO J1 = 0 , JPNVX
        IF ( ITOTW(J1).NE.0 ) THEN
          ZTOTW(J1)  = 100.0
          ZCORW(J1)  = 100.0 * REAL(ICORW(J1)) / REAL(ITOTW(J1))
          ZINCW1(J1) = 100.0 * REAL(IINCW1(J1)) / REAL(ITOTW(J1))
          ZINCW2(J1) = 100.0 * REAL(IINCW2(J1)) / REAL(ITOTW(J1))
          IF ( IINCW3(J1)+IINCW4(J1).GT.0 )
     &     ZINCW3(J1) = 100.0 * REAL(IINCW3(J1)) /
     &     REAL( IINCW3(J1) + IINCW4(J1) )
          ZINCW4(J1) = 100.0 * REAL(IINCW4(J1)) / REAL(ITOTW(J1))
          ZINCW5(J1) = 100.0 * REAL(IINCW5(J1)) / REAL(ITOTW(J1))
        ENDIF
      ENDDO

      DO J1=1,JPNOTP
        DO J2 = 1 , 7
          IF (IOLINO(J1,J2).NE.0)
     &      WRITE (CLLINO(J1,J2),'(I9)') IOLINO(J1,J2)
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!  - 2 -  Impressions
!         -----------


      WRITE (NULOUT,301)

      DO J1 = 0 , JPNVX
        WRITE (NULOUT,302) CLONE(J1),
     &                     (IWTOT(JT,J1),ZWTOT(JT,J1),JT = 1,7),
     &                     ITOTW(J1),ZTOTW(J1)
        WRITE (NULOUT,304) (IWCQ1(JT,J1),ZWINC1(JT,J1),JT = 1,7),
     &                     IINCW1(J1),ZINCW1(J1)
        WRITE (NULOUT,310) (IWCQ4(JT,J1),ZWINC4(JT,J1),JT = 1,7),
     &                     IINCW4(J1),ZINCW4(J1)
        WRITE (NULOUT,305) (IWCQ2(JT,J1),ZWINC2(JT,J1),JT = 1,7),
     &                     IINCW2(J1),ZINCW2(J1)
        WRITE (NULOUT,303) (IWCOR(JT,J1),ZWCOR(JT,J1),JT = 1,7),
     &                     ICORW(J1),ZCORW(J1)
        WRITE (NULOUT,309) (IWCQ3(JT,J1),ZWINC3(JT,J1),JT = 1,7),
     &                     IINCW3(J1),ZINCW3(J1)
        WRITE (NULOUT,311) (IWCQ5(JT,J1),ZWINC5(JT,J1),JT = 1,7),
     &                     IINCW5(J1),ZINCW5(J1)
        IF ( J1.NE.JPNVX ) WRITE (NULOUT,306)
      ENDDO

      WRITE (NULOUT,307) ((CLLINO(JT,JW),JT = 1,7),JW = 1,7)
      WRITE (NULOUT,308) (IOBSLN(JT),JT = 1,7)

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
