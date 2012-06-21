      SUBROUTINE CAAPAR
!--------------------------------------------------------------------
!  DK CAAPAR : Statistiques sur l'utilisation des observations
!  ---------   dans l'analyse CANARI
!  auteur        : P.Moll  01/93
!  modifications : V.Casse  08/93  Ph.Caille  04/96
!--------------------------------------------------------------------
!  Arguments d'entree   : neant
!  ------------------
!  Arguments de sortie  : impressions
!  -------------------
!  Sous-programme amont : CANADA
!  --------------------
!  Sous-programmes aval : neant
!  --------------------
!--------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MUTILW
      USE YOMANCS  , ONLY : RMDI
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,
     &            NCMOTP   ,NCMNLV   ,NCMTLA
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMESQN  ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE QAKEKI   , ONLY : NCQFCO
      USE YOMCT0   , ONLY : LELAM

      IMPLICIT LOGICAL(L)


      INTEGER   ITOT(18,10,16), IACU(18,10,16), IDIS(18,10,16)
      INTEGER   ITOTT(18,10),   IACUT(18,10),   IDIST(18,10)
      INTEGER   ITOTTT(10),     IACUTT(10),     IDISTT(10)
      REAL      ZVAR(18,10,16), ZVART(18,10),   ZVARTT(10)
      REAL      ZPRESS(15)
      CHARACTER CLNOM(18)*34, CLTYPO(10)*13, CLPRE(16)*34

#include "fcobs.h"
#include "qabitu.h"

!--------------------------------------------------------------------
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

!  Initialisation tableaux locaux de calcul

      IDISTT  = 0
      ITOTTT  = 0
      IACUTT  = 0
      ZVARTT  = 0.
      IDIST   = 0
      ITOTT   = 0
      IACUT   = 0
      ZVART   = 0.
      IDIS    = 0
      ITOT    = 0
      IACU    = 0
      ZVAR    = 0.
      IDISTTT = 0
      ITOTTTT = 0
      IACUTTT = 0
      ZVARTTT = 0.
      IPP     = 0

!--------------------------------------------------------------------
!  - 2 -  Statistiques sur les observations
!         ---------------------------------


      DO JOBS = 1 , NOBTOT
        IADO   = MOBPNT(JOBS)
        IF ( LELAM .AND. ROBSAR(IADO+NCMTLA).EQ.RMDI ) GOTO 204
        INLV   = INTREA(ROBSAR(IADO+NCMNLV))
        ITYP   = INTREA(ROBSAR(IADO+NCMOTP))
        ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
        ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))

        DO JW = 1 , INLV
          IADW = IADO + ICMHLN + (JW-1)*ICMBLN
          IVNM  = INTREA(ROBSAR(IADW+NCMVNM))
          ZPIO  = ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO)
          IVVNM = 18
          IF ( IVNM.EQ.NVNUMB( 1) ) IVVNM = 1
          IF ( IVNM.EQ.NVNUMB( 2) ) IVVNM = 2
          IF ( IVNM.EQ.NVNUMB( 3) ) IVVNM = 3
          IF ( IVNM.EQ.NVNUMB( 5) ) IVVNM = 4
          IF ( IVNM.EQ.NVNUMB( 8) ) IVVNM = 5
          IF ( IVNM.EQ.NVNUMB( 4) ) IVVNM = 6
          IF ( IVNM.EQ.NVNUMB( 7) ) IVVNM = 7
          IF ( IVNM.EQ.NVNUMB(10) ) IVVNM = 8
          IF ( IVNM.EQ.NVNUMB(12) ) IVVNM = 9
          IF ( IVNM.EQ.NVNUMB(34) ) IVVNM = 10
          IF ( IVNM.EQ.NVNUMB(46) ) IVVNM = 11
          IF ( IVNM.EQ.NVNUMB(51) ) IVVNM = 12
          IF ( IVNM.EQ.NVNUMB(52) ) IVVNM = 13
          IF ( IVNM.EQ.NVNUMB(53) ) IVVNM = 14
          IF ( IVNM.EQ.NVNUMB(56) ) IVVNM = 15
          IF ( IVNM.EQ.NVNUMB(57) ) IVVNM = 16
          IF ( IVNM.EQ.NVNUMB(58) ) IVVNM = 17

          DO JIPP=1,15
            IPP = JIPP
            IF ( ZPIO.GE.ZPRESS(JIPP) ) GOTO 202
          ENDDO

          IPP = 16
 202      CONTINUE

          INOWU  = INTREA(ROBSAR(IADW+NCMESQN))
          INUT   = MUTILW(INOWU)
          IFLG   = INTREA(ROBSAR(IADW+NCMFLG))
          ICQFCO = KBITLU(IFLG,NCQFCO,1)

          ITOTTTT              = ITOTTTT + 1
          ITOTTT(ITYP)         = ITOTTT(ITYP)+ 1
          ITOTT(IVVNM,ITYP)    = ITOTT(IVVNM,ITYP) + 1
          ITOT(IVVNM,ITYP,IPP) = ITOT(IVVNM,ITYP,IPP) + 1

          IF ( ICQFCO.EQ.1 ) THEN
            IACUTTT              = IACUTTT + INUT
            IACUTT(ITYP)         = IACUTT(ITYP) + INUT
            IACUT(IVVNM,ITYP)    = IACUT(IVVNM,ITYP) + INUT
            IACU(IVVNM,ITYP,IPP) = IACU(IVVNM,ITYP,IPP) + INUT
            IDIS(IVVNM,ITYP,IPP) = IDIS(IVVNM,ITYP,IPP) + 1
            IDIST(IVVNM,ITYP)    = IDIST(IVVNM,ITYP) + 1
            IDISTT(ITYP)         = IDISTT(ITYP) + 1
            IDISTTT              = IDISTTT + 1
          ENDIF

        ENDDO

  204   continue
      ENDDO

      DO JOBS = 1 , NOBTOT
        IADO   = MOBPNT(JOBS)
        IF ( LELAM .AND. ROBSAR(IADO+NCMTLA).EQ.RMDI ) GOTO 208
        INLV   = INTREA(ROBSAR(IADO+NCMNLV))
        ITYP   = INTREA(ROBSAR(IADO+NCMOTP))
        ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
        ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))

        DO JW = 1 , INLV
          IADW  = IADO + ICMHLN + (JW-1)*ICMBLN
          IVNM  = INTREA(ROBSAR(IADW+NCMVNM))
          ZPIO  = ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO)
          IVVNM = 18
          IF ( IVNM.EQ.NVNUMB( 1) ) IVVNM = 1
          IF ( IVNM.EQ.NVNUMB( 2) ) IVVNM = 2
          IF ( IVNM.EQ.NVNUMB( 3) ) IVVNM = 3
          IF ( IVNM.EQ.NVNUMB( 5) ) IVVNM = 4
          IF ( IVNM.EQ.NVNUMB( 8) ) IVVNM = 5
          IF ( IVNM.EQ.NVNUMB( 4) ) IVVNM = 6
          IF ( IVNM.EQ.NVNUMB( 7) ) IVVNM = 7
          IF ( IVNM.EQ.NVNUMB(10) ) IVVNM = 8
          IF ( IVNM.EQ.NVNUMB(12) ) IVVNM = 9
          IF ( IVNM.EQ.NVNUMB(34) ) IVVNM = 10
          IF ( IVNM.EQ.NVNUMB(46) ) IVVNM = 11
          IF ( IVNM.EQ.NVNUMB(51) ) IVVNM = 12
          IF ( IVNM.EQ.NVNUMB(52) ) IVVNM = 13
          IF ( IVNM.EQ.NVNUMB(53) ) IVVNM = 14
          IF ( IVNM.EQ.NVNUMB(56) ) IVVNM = 15
          IF ( IVNM.EQ.NVNUMB(57) ) IVVNM = 16
          IF ( IVNM.EQ.NVNUMB(58) ) IVVNM = 17

          DO JIPP=1,15
            IPP = JIPP
            IF ( ZPIO.GE.ZPRESS(JIPP) ) GOTO 206
          ENDDO

          IPP = 16
 206      CONTINUE

          INOWU   = INTREA(ROBSAR(IADW+NCMESQN))
          INUT    = MUTILW(INOWU)
          IFLG    = INTREA(ROBSAR(IADW+NCMFLG))
          ICQFCO  = KBITLU(IFLG,NCQFCO,1)
          ZCON    = 0.
          ZCONT   = 0.
          ZCONTT  = 0.
          ZCONTTT = 0.

          IF ( IDIS(IVVNM,ITYP,IPP).NE.0 ) 
     &       ZCON = REAL(INUT) - REAL(IACU(IVVNM,ITYP,IPP))
     &              / REAL(IDIS(IVVNM,ITYP,IPP))
          IF ( IDIST(IVVNM,ITYP).NE.0 )
     &       ZCONT = REAL(INUT) - REAL(IACUT(IVVNM,ITYP))
     &               / REAL(IDIST(IVVNM,ITYP))
          IF ( IDISTT(ITYP).NE.0 )
     &       ZCONTT = REAL(INUT) - REAL(IACUTT(ITYP))
     &                / REAL(IDISTT(ITYP))
          IF ( IDISTTT.NE.0 )
     &       ZCONTTT = REAL(INUT) - REAL(IACUTTT)/REAL(IDISTTT)

          IF ( ICQFCO.EQ.1 ) THEN
            IF ( IDIS(IVVNM,ITYP,IPP).NE.0 ) ZVAR(IVVNM,ITYP,IPP) =
     &       ZVAR(IVVNM,ITYP,IPP)+(ZCON**2)/REAL(IDIS(IVVNM,ITYP,IPP))
            IF ( IDIST(IVVNM,ITYP).NE.0 ) ZVART(IVVNM,ITYP) = 
     &       ZVART(IVVNM,ITYP)+(ZCONT**2)/REAL(IDIST(IVVNM,ITYP))
            IF ( IDISTT(ITYP).NE.0 ) ZVARTT(ITYP) = 
     &       ZVARTT(ITYP) + (ZCONTT**2)/REAL(IDISTT(ITYP))
            IF ( IDISTTT.NE.0 ) ZVARTTT = 
     &       ZVARTTT + (ZCONTTT**2)/REAL(IDISTTT)
          ENDIF

        ENDDO

  208   continue
      ENDDO

!--------------------------------------------------------------------
!  - 3 -  Impressions des diagnostics
!         ---------------------------


      WRITE (NULOUT,404)
      IF ( IDISTTT.EQ.0 ) GOTO 500
      ZMOYTTT = REAL(IACUTTT)/REAL(IDISTTT)
      WRITE (NULOUT,408) IACUTTT,IDISTTT,ITOTTTT,ZMOYTTT,SQRT(ZVARTTT)

      DO JT=1,10
        IF ( IDISTT(JT).EQ.0 ) GOTO 303
        WRITE (NULOUT,401) CLTYPO(JT)
        ZMOYTT = REAL(IACUTT(JT))/REAL(IDISTT(JT))
        WRITE (NULOUT,402) IACUTT(JT),IDISTT(JT),ITOTTT(JT),ZMOYTT,
     &                     SQRT(ZVARTT(JT))
        DO JJ=1,18
          IF ( IDIST(JJ,JT).EQ.0 ) GOTO 302
          ZMOYT = REAL(IACUT(JJ,JT))/REAL(IDIST(JJ,JT))
          WRITE (NULOUT,403) CLNOM(JJ),
     &                       IACUT(JJ,JT),IDIST(JJ,JT),ITOTT(JJ,JT),
     &                       ZMOYT,SQRT(ZVART(JJ,JT))

          DO JA=1,16
            IF ( IDIS(JJ,JT,JA).EQ.0 ) GOTO 301
            ZMOY = REAL(IACU(JJ,JT,JA))/REAL(IDIS(JJ,JT,JA))
            WRITE (NULOUT,403) CLPRE(JA),IACU(JJ,JT,JA),
     &                         IDIS(JJ,JT,JA),ITOT(JJ,JT,JA),
     &                         ZMOY,SQRT(ZVAR(JJ,JT,JA))
  301       continue
          ENDDO

  302     continue
        ENDDO

  303   continue
      ENDDO

!--------------------------------------------------------------------
!  - 4 -  Formats
!         -------


 401  FORMAT(//,'    Type d''observations : ',A13,/,
     &       '    -------------------              ',
     &       '  util. total  autorises  total     moy.     ec.-type')
 402  FORMAT(' tous parametres confondus      :    ',
     &       I12,3X,I7,2X,I7,3X,F7.2,3X,F7.2)
 403  FORMAT(A34,3X,I12,3X,I7,2X,I7,3X,F7.2,3X,F7.2)
 404  FORMAT(//,'     *********************************************',
     &       '***********************',/,'     *  Impression des di',
     &       'agnostics d''utilisation numerique (s/p CAAPAR) *',/,
     &       '     ************************************************',
     &       '********************',//)
 408  FORMAT(' tous messages confondus        :    ',
     &       I12,3X,I7,2X,I7,3X,F7.2,3X,F7.2)

!--------------------------------------------------------------------
 500  RETURN
      END SUBROUTINE CAAPAR
