      SUBROUTINE CAVIAR (KOPT)
!-----------------------------------------------------------------------
!  DK CAVIAR : Statistiques sur l'utilisation des observations
!  ---------   dans l'analyse CANARI

!  auteur        : P.Moll 01/92
!  modifications : P.Moll 01/93, V.Casse 10/93, Ph.Caille 04/96
!-----------------------------------------------------------------------
!  Sequence d'appel     : CALL CAVIAR ( KOPT )
!  ----------------
!  Arguments d'entree   :
!  ------------------
!    KOPT   : = 1  resultats sur l'analyse de Ps
!             = 2  resultats sur l'analyse de T,u,v
!             = 3  resultats sur l'analyse de Hu
!             = 4  resultats sur l'ensemble des analyses
!             = 5  resultats sur l'analyse de T 2m
!             = 6  resultats sur l'analyse de Hu 2m
!             = 7  resultats sur l'analyse de uv 10m
!             = 8  resultats sur l'analyse de SST
!             = 9  resultats sur l'analyse de precipitations (neige)

!  Arguments de sortie  : impressions
!  -------------------
!  Sous-programme amont : CANARI
!  --------------------
!  Sous-programmes aval :
!  --------------------
!  COMMON utilises      : QAKEKI
!  ---------------        YOMMVO   - YOMOBSET - YOMDIM
!                         YOMDIMG  - YOMDDROA - YOMOAHDR
!                         YOMOABDY - YOMNUMBR - YOMOCTP
!                         YOMLUN   - YOMOBA
!-----------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,
     &            NCMOTP   ,NCMNLV   ,NCMLAT   ,NCMTLA
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE QAKEKI   , ONLY : NCQFCO   ,NCUPS    ,NCUUVT   ,NCUHU    ,
     &            NCUT2M   ,NCUH2M   ,NCUV10   ,NCURR    ,NCUSST
      USE YOMCT0   , ONLY : LELAM
      USE YOMANCS  , ONLY : RMDI     ,RDEGREES

      IMPLICIT LOGICAL(L)


      INTEGER   IUTILT(9)
      INTEGER   IUTI(18,10,16,5),ITOT(18,10,16,5),IDIS(18,10,16,5)
      INTEGER   IUTIT(18,10,16),ITOTT(18,10,16),IDIST(18,10,16)
      INTEGER   IUTITT(18,10),ITOTTT(18,10),IDISTT(18,10)
      INTEGER   IUTITTT(10),ITOTTTT(10),IDISTTT(10)
      REAL      ZPRESS(15)
      CHARACTER CLNOM(18)*34,CLTYPO(10)*13,CLPRE(16)*34,CLZON(5)*34

#include "fcobs.h"
#include "qabitu.h"

!-----------------------------------------------------------------------
!  - 1 -  Initialisations diverses
!         ------------------------


      CLNOM( 1)  =  ' vent zonal                     : '
      CLNOM( 2)  =  ' vent meridien                  : '
      CLNOM( 3)  =  ' geopotentiel                   : '
      CLNOM( 4)  =  ' humidite relative (niveau)     : '
      CLNOM( 5)  =  ' temperature                    : '
      CLNOM( 6)  =  ' epaisseur                      : '
      CLNOM( 7)  =  ' humidite relative a 2 metres   : '
      CLNOM( 8)  =  ' temperature a 2 metres         : '
      CLNOM( 9)  =  ' temperature de surface         : '
      CLNOM(10)  = ' taux de precipitations         : '
      CLNOM(11)  = ' quantite de neige              : '
      CLNOM(12)  = ' radiance brute                 : '
      CLNOM(13)  = ' fraction nuageuse              : '
      CLNOM(14)  = ' scatterometre                  : '
      CLNOM(15)  = ' vent zonal a 10 metres         : '
      CLNOM(16)  = ' vent meridien a 10 metres      : '
      CLNOM(17)  = ' humidite relative de couche    : '
      CLNOM(18)  = ' non repertorie                 : '

      CLTYPO( 1) = 'SYNOP        '
      CLTYPO( 2) = 'AIREP        '
      CLTYPO( 3) = 'SATOB        '
      CLTYPO( 4) = 'DRIBU        '
      CLTYPO( 5) = 'TEMP         '
      CLTYPO( 6) = 'PILOT        '
      CLTYPO( 7) = 'SATEM        '
      CLTYPO( 8) = 'PAOB         '
      CLTYPO( 9) = 'SCATTEROMETRE'
      CLTYPO(10) = 'RADIANCE     '

      CLPRE( 1)  = '        superieure a 1000 hPa   : '
      CLPRE( 2)  = '       entre 1000 et  850 hPa   : '
      CLPRE( 3)  = '       entre  850 et  700 hPa   : '
      CLPRE( 4)  = '       entre  700 et  500 hPa   : '
      CLPRE( 5)  = '       entre  500 et  400 hPa   : '
      CLPRE( 6)  = '       entre  400 et  300 hPa   : '
      CLPRE( 7)  = '       entre  300 et  250 hPa   : '
      CLPRE( 8)  = '       entre  250 et  200 hPa   : '
      CLPRE( 9)  = '       entre  200 et  150 hPa   : '
      CLPRE(10)  = '       entre  150 et  100 hPa   : '
      CLPRE(11)  = '       entre  100 et   70 hPa   : '
      CLPRE(12)  = '       entre   70 et   50 hPa   : '
      CLPRE(13)  = '       entre   50 et   30 hPa   : '
      CLPRE(14)  = '       entre   30 et   20 hPa   : '
      CLPRE(15)  = '       entre   20 et   10 hPa   : '
      CLPRE(16)  = '        inferieure a   10 hPa   : '

      ZPRESS( 1) = LOG(100000.)
      ZPRESS( 2) = LOG( 85000.)
      ZPRESS( 3) = LOG( 70000.)
      ZPRESS( 4) = LOG( 50000.)
      ZPRESS( 5) = LOG( 40000.)
      ZPRESS( 6) = LOG( 30000.)
      ZPRESS( 7) = LOG( 25000.)
      ZPRESS( 8) = LOG( 20000.)
      ZPRESS( 9) = LOG( 15000.)
      ZPRESS(10) = LOG( 10000.)
      ZPRESS(11) = LOG(  7000.)
      ZPRESS(12) = LOG(  5000.)
      ZPRESS(13) = LOG(  3000.)
      ZPRESS(14) = LOG(  2000.)
      ZPRESS(15) = LOG(  1000.)

      CLZON( 1)  = '            zone  60 / 90 dg    : '
      CLZON( 2)  = '            zone  20 / 60 dg    : '
      CLZON( 3)  = '            zone -20 / 20 dg    : '
      CLZON( 4)  = '            zone -60 / -20 dg   : '
      CLZON( 5)  = '            zone -90 / -60 dg   : '

      IDISTTT  = 0
      ITOTTTT  = 0
      IUTITTT  = 0
      IDISTT   = 0
      ITOTTT   = 0
      IUTITT   = 0
      IDIST    = 0
      ITOTT    = 0
      IUTIT    = 0
      IDIS     = 0
      ITOT     = 0
      IUTI     = 0
      IDISTTTT = 0
      ITOTTTTT = 0
      IUTITTTT = 0

!-----------------------------------------------------------------------
!  - 2 -  Statistiques sur les observations
!         ---------------------------------


      DO JOBS = 1 , NOBTOT
        IADO  = MOBPNT(JOBS)
        IF ( LELAM .AND. ROBSAR(IADO+NCMTLA).EQ.RMDI ) GOTO 204
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
        ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
        ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
        INLV   = INTREA(ROBSAR(IADO+NCMNLV))
        ITYP   = INTREA(ROBSAR(IADO+NCMOTP))
        ZLAT   = ROBSAR(IADO+NCMLAT)*RDEGREES
        ILA    = 1
        IF ( ZLAT.LE. 60. .AND. ZLAT.GT. 20. ) ILA = 2
        IF ( ZLAT.LE. 20. .AND. ZLAT.GT.-20. ) ILA = 3
        IF ( ZLAT.LE.-20. .AND. ZLAT.GT.-60. ) ILA = 4
        IF ( ZLAT.LE.-60.                    ) ILA = 5

        DO JW = 1 , INLV
          IADW  = IADO + ICMHLN + (JW-1)*ICMBLN
          IVNM  = INTREA(ROBSAR(IADW+NCMVNM))
          ZPIO  = ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO)
          IVVNM = 18
          IF ( IVNM.EQ.NVNUMB( 1) ) IVVNM =  1
          IF ( IVNM.EQ.NVNUMB( 2) ) IVVNM =  2
          IF ( IVNM.EQ.NVNUMB( 3) ) IVVNM =  3
          IF ( IVNM.EQ.NVNUMB( 5) ) IVVNM =  4
          IF ( IVNM.EQ.NVNUMB( 8) ) IVVNM =  5
          IF ( IVNM.EQ.NVNUMB( 4) ) IVVNM =  6
          IF ( IVNM.EQ.NVNUMB( 7) ) IVVNM =  7
          IF ( IVNM.EQ.NVNUMB(10) ) IVVNM =  8
          IF ( IVNM.EQ.NVNUMB(12) ) IVVNM =  9
          IF ( IVNM.EQ.NVNUMB(34) ) IVVNM = 10
          IF ( IVNM.EQ.NVNUMB(46) ) IVVNM = 11
          IF ( IVNM.EQ.NVNUMB(51) ) IVVNM = 12
          IF ( IVNM.EQ.NVNUMB(52) ) IVVNM = 13
          IF ( IVNM.EQ.NVNUMB(53) ) IVVNM = 14
          IF ( IVNM.EQ.NVNUMB(56) ) IVVNM = 15
          IF ( IVNM.EQ.NVNUMB(57) ) IVVNM = 16
          IF ( IVNM.EQ.NVNUMB(58) ) IVVNM = 17

          IFLG      = INTREA(ROBSAR(IADW+NCMFLG))
          IUTILT(1) = KBITLU(IFLG,NCUPS,1)
          IUTILT(2) = KBITLU(IFLG,NCUUVT,1)
          IUTILT(3) = KBITLU(IFLG,NCUHU,1)
          IUTILT(5) = KBITLU(IFLG,NCUT2M,1)
          IUTILT(6) = KBITLU(IFLG,NCUH2M,1)
          IUTILT(7) = KBITLU(IFLG,NCUV10,1)
          IUTILT(8) = KBITLU(IFLG,NCUSST,1)
          IUTILT(9) = KBITLU(IFLG,NCURR,1)
          IUTILT(4) = MAX(IUTILT(1),IUTILT(2),IUTILT(3),
     &                     IUTILT(5),IUTILT(6),IUTILT(7),
     &                     IUTILT(8),IUTILT(9))
          ICQUTIL   = IUTILT(KOPT)
          ICQFCO    = KBITLU(IFLG,NCQFCO,1)

          DO JIPP = 1 , 15
            IPP = JIPP
            IF ( ZPIO.GE.ZPRESS(JIPP) ) GOTO 202
          ENDDO
          IPP=16
 202      CONTINUE

          ITOTTTTT                 = ITOTTTTT + 1
          ITOTTTT(ITYP)            = ITOTTTT(ITYP)+ 1
          ITOTTT(IVVNM,ITYP)       = ITOTTT(IVVNM,ITYP) + 1
          ITOTT(IVVNM,ITYP,IPP)    = ITOTT(IVVNM,ITYP,IPP) + 1
          ITOT(IVVNM,ITYP,IPP,ILA) = ITOT(IVVNM,ITYP,IPP,ILA) + 1

          IF ( ICQFCO.EQ.1 ) THEN
            IDIS(IVVNM,ITYP,IPP,ILA) = IDIS(IVVNM,ITYP,IPP,ILA)+1
            IDIST(IVVNM,ITYP,IPP)    = IDIST(IVVNM,ITYP,IPP) + 1
            IDISTT(IVVNM,ITYP)       = IDISTT(IVVNM,ITYP) + 1
            IDISTTT(ITYP)            = IDISTTT(ITYP) + 1
            IDISTTTT                 = IDISTTTT + 1
          ENDIF

          IF ( ICQUTIL.EQ.1 ) THEN
            IUTI(IVVNM,ITYP,IPP,ILA) = IUTI(IVVNM,ITYP,IPP,ILA)+1
            IUTIT(IVVNM,ITYP,IPP)    = IUTIT(IVVNM,ITYP,IPP) + 1
            IUTITT(IVVNM,ITYP)       = IUTITT(IVVNM,ITYP) + 1
            IUTITTT(ITYP)            = IUTITTT(ITYP) + 1
            IUTITTTT                 = IUTITTTT + 1
          ENDIF

        ENDDO

  204   continue
      ENDDO

!--------------------------------------------------------------------
!  - 3 -  Impressions des diagnostics
!         ---------------------------


      IF ( KOPT.EQ.1 ) THEN
        WRITE (NULOUT,404)
      ELSEIF ( KOPT.EQ.2 ) THEN
        WRITE (NULOUT,405)
      ELSEIF ( KOPT.EQ.3 ) THEN
        WRITE (NULOUT,406)
      ELSEIF ( KOPT.EQ.4 )THEN
        WRITE (NULOUT,407)
      ENDIF

      IF ( IDISTTTT.EQ.0 ) GOTO 500

      ZPCTU = 100. * REAL(IUTITTTT) / REAL(IDISTTTT)
      ZPCTD = 100. * REAL(IDISTTTT) / REAL(ITOTTTTT)
      WRITE (NULOUT,408) IUTITTTT,ZPCTU,IDISTTTT,ZPCTD,ITOTTTTT

      DO JT = 1 , 10
        IF ( IDISTTT(JT).EQ.0 ) GOTO 304
        ZPCTU = 100. * REAL(IUTITTT(JT)) / REAL(IDISTTT(JT))
        ZPCTD = 100. * REAL(IDISTTT(JT)) / REAL(ITOTTTT(JT))
        WRITE (NULOUT,401) CLTYPO(JT)
        WRITE (NULOUT,402) IUTITTT(JT),ZPCTU,IDISTTT(JT),
     &                     ZPCTD,ITOTTTT(JT)

        DO JJ = 1 , 18
          IF ( IDISTT(JJ,JT).EQ.0 ) GOTO 303
          ZPCTU = 100. * REAL(IUTITT(JJ,JT)) / REAL(IDISTT(JJ,JT))
          ZPCTD = 100. * REAL(IDISTT(JJ,JT)) / REAL(ITOTTT(JJ,JT))
          WRITE (NULOUT,403) CLNOM(JJ),IUTITT(JJ,JT),ZPCTU,
     &                       IDISTT(JJ,JT),ZPCTD,ITOTTT(JJ,JT)

          DO JA = 1 , 16
            IF ( IDIST(JJ,JT,JA).EQ.0 ) GOTO 302
            ZPCTU = 100. * REAL(IUTIT(JJ,JT,JA)) /
     &              REAL(IDIST(JJ,JT,JA))
            ZPCTD = 100. * REAL(IDIST(JJ,JT,JA)) /
     &              REAL(ITOTT(JJ,JT,JA))
            WRITE (NULOUT,403) CLPRE(JA),IUTIT(JJ,JT,JA),ZPCTU,
     &                         IDIST(JJ,JT,JA),ZPCTD,ITOTT(JJ,JT,JA)
            IF ( KOPT.NE.4 ) GOTO 303

            DO JZ = 1 , 5
              IF ( IDIS(JJ,JT,JA,JZ).EQ.0 ) GOTO 301
              ZPCTU = 100. * REAL(IUTI(JJ,JT,JA,JZ)) /
     &                REAL(IDIS(JJ,JT,JA,JZ))
              ZPCTD = 100. * REAL(IDIS(JJ,JT,JA,JZ)) /
     &                REAL(ITOT(JJ,JT,JA,JZ))
              WRITE (NULOUT,403) CLZON(JZ),IUTI(JJ,JT,JA,JZ),ZPCTU,
     &                           IDIS(JJ,JT,JA,JZ),ZPCTD,
     &                           ITOT(JJ,JT,JA,JZ)
  301         continue
            ENDDO

  302       continue
          ENDDO

  303     continue
        ENDDO

  304   continue
      ENDDO

!--------------------------------------------------------------------
!  - 4 -  Formats
!         -------


 401  FORMAT(//,'    Type d''observations : ',A13,'          nombre',
     &       ' de parametres',/,'    -------------------           ',
     &       '    utilises    controles corrects  presents',/)
 402  FORMAT(' tous parametres confondus      : ',I5,' (',F5.1,' %)',
     &       3X,I5,' (',F5.1,' %)',4X,I5,/)
 403  FORMAT(A34,I5,' (',F5.1,' %)',3X,I5,' (',F5.1,' %)',4X,I5)
 404  FORMAT(//,'     *********************************************',
     &       '***********************',/,'     *  Impression des di',
     &       'agnostics d''utilisation pour Ps  (s/p CAVIAR)  *',/,
     &       '     ************************************************',
     &       '********************',///,
     &       '     Analyse de Ps                               no',
     &       'mbre de parametres',/,'    ===============           ',
     &       '        utilises    controles corrects  presents',/)
 405  FORMAT(//,'     *********************************************',
     &       '**************************',/,'     *  Impression des',
     &       ' diagnostics d''utilisation pour T,u,v  (s/p CAVIAR) ',
     &       ' *',/,'     *****************************************',
     &       '******************************',///,
     &       '     Analyse de T, U, V                          no',
     &       'mbre de parametres',/,'    ====================      ',
     &       '        utilises    controles corrects  presents',/)
 406  FORMAT(//,'     *********************************************',
     &       '***********************',/,'     *  Impression des di',
     &       'agnostics d''utilisation pour Hu  (s/p CAVIAR)  *',/,
     &       '     ************************************************',
     &       '********************',///,
     &       '     Analyse de Hu                               no',
     &       'mbre de parametres',/,'    ===============           ',
     &       '        utilises    controles corrects  presents',/)
 407  FORMAT(//,'     *********************************************',
     &       '***************************',/,'     *  Impression de',
     &       's diagnostics d''utilisation pour CANARI  (s/p CAVIAR',
     &       ')  *',/,'     ***************************************',
     &       '*********************************',///,
     &       '     Analyse complete                            no',
     &       'mbre de parametres',/,'    ==================        ',
     &       '        utilises    controles corrects  presents',/)
 408  FORMAT(' tous messages confondus        :',I6,' (',F5.1,' %)',
     &       2X,I6,' (',F5.1,' %)',3X,I6)

!--------------------------------------------------------------------
 500  RETURN
      END SUBROUTINE CAVIAR
