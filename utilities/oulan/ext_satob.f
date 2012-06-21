      SUBROUTINE EXT_SATOB(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     &                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      PARAMETER ( JP_NBX_PAR = 3      )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS            *   20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE             *   14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)       *   15
      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(5,KNBMESS)   *   80
      CHARACTER  CL_FROM          * 127 , CL_ORDER                *  127
      CHARACTER  CL_BASE          *   1 , CL_WHERE                * 1023
      CHARACTER  CL_AUTORISATION  *  30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(30,KNBMESS) , I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(30,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC*12,CLIDSB*12,CLNOSAT(8)*3
      CHARACTER  CLSATOUT(10)*3,CLNBSATOUT(10)*6
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      INTEGER    INBMSB(8),INBSATOUT(10)
      INTEGER    ICMASAT(0:9)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)


#include "oulan_yombitu.h"

      KNBMECR = 0
      KPLEIN  = 0

      DO J=1,127
        CL_FROM(J:J)  = ' '
        CL_ORDER(J:J) = ' '
      ENDDO

      DO J=1,1023
        CL_WHERE(J:J)  = ' '
      ENDDO

      DO J=1,8
        CLNOSAT(J) = '   '
        INBMSB(J)  = 0
      ENDDO

      INBSB    = 0

      ICMASAT(0) = 62
      ICMASAT(1) = 68
      ICMASAT(2) = 60
      ICMASAT(3) = 64
      ICMASAT(4) = 63
      ICMASAT(5) = 69
      ICMASAT(6) = 69
      ICMASAT(7) = 69
      ICMASAT(8) = 69
      ICMASAT(9) = 69

      INCQ(0)  = 0
      INCQ(1)  = 2
      INCQ(2)  = 3
      INCQ(3)  = 1

      ICQUN    = 1

      DO J=1,10
        CLNBSATOUT(J) = '      '
        CLSATOUT(J)   = '   '
        INBSATOUT(J)  = 0
      ENDDO

      I_NB_SAT_OUT = 0

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
      CL_BASE(1:1)        = 'Y'
      CL_WHERE(1:19)      = ' and dd is not null'

      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS

      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE

      DO J2=1,KNBMESS
        CL_DONNEES(1,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(2,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(3,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(4,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(5,J2) = '                              '//
     S    '                                                     '
        DO J1=1,30
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

      CALL RDLLTDOMCLAUSE( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                     CL_MAX_DATE , CL_AUTORISATION ,
     &                     CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                     CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     &                     CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     &                     I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                     DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     &                     I_NBRE_STAT , CL_FROM , CL_WHERE ,
     &                     CL_ORDER , CL_BASE , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S     I_CODE_RETOUR_EXT.NE.1       ) THEN
        PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      I252  = 0
      I253  = 0
      I254  = 0

      OBS_BCLE: DO JO=1,I_NB_MESS
        IF ( Z_DONNEES(16,JO).EQ.RABSI .OR.
     &       I_CQ_BDM(16,JO).EQ.2            ) CYCLE OBS_BCLE
        IF ( LCUTOFF .AND. 
     &       CL_DONNEES(1,JO)(1:14).GT.CDATFIN(4) ) CYCLE OBS_BCLE
        IRLN    = NABSO
        IOTP    = NABSO
        IOCH    = NABSO
        ZLAT    = RABSO
        ZLON    = RABSO
        IDAT    = NABSO
        IETM    = NABSO
        ZALT    = RABSO
        INLV    = NABSO
        IRFL    = 11111
        ISTD    = 0
        CLINDIC = 12H '        '
        CLLAT   = 12H
        CLLON   = 12H
        ICQLAT  = 1
        ICQLON  = 1
        ICQDAT  = 1
        ICQETM  = 1
        ICQALT  = 1

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSATOB
        ZLAT = Z_DONNEES(14,JO)
        ZLON = Z_DONNEES(15,JO)
        IF ( I_CQ_BDM(14,JO).EQ.2 .OR. I_CQ_BDM(15,JO).EQ.2 )
     &    CYCLE OBS_BCLE
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH    = 0
        IMETMES = 0
        INOSAT  = 69

!   methode de mesure des vents
!  -----------------------------

!   1 vents derives du deplacement des nuages dans le canal infra-rouge
!   2 vents derives du deplacement des nuages dans le canal visible
!   3 vents derives des mouvements des nuages dans le canal vapeur d'eau
!   4 vents derives des mouvements des nuages dans les canaux spectraux combines

        IF ( Z_DONNEES(2,JO).NE.RABSI ) IMETMES = NINT(Z_DONNEES(2,JO))

!   origine        --------- BDM ---------           CMAFOC
!                 I1I2I2  ->  I6I6I6 F3F3F3        OCH   SID
!  ---------------------------------------------------------------------------
!   Meteosat-5      005         052    254          62   052     Europe
!   Meteosat-6      006         053    254          62   053     Europe
!   Meteosat-7                  054    254          62   054     Europe
!   GMS-5           105         152     34          68   152     Japon
!   GOES-8        221/252       252      7          60   252     Etats-Unis
!   GOES-9        222/253       253      7          60   253     Etats-Unis
!   GOES-10         254         254      7          60   254     Etats-Unis
!   Indsat          420                             63   420     Inde
!   autre             ?                             69

        IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(1,JO) )
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          ILPREND = 0
          DO JSAT=1,MNBSATSEL(N_SATOB)
            IF ( IINDIC.EQ.MNOSATSEL(N_SATOB,JSAT) ) ILPREND = 1
          ENDDO
          IF ( ILPREND.EQ.0 ) THEN
            ILYEST = 0
            DO JSAT=1,I_NB_SAT_OUT
              IF ( CLINDIC(8:10).EQ.CLSATOUT(JSAT) ) ILYEST = JSAT
            ENDDO
            IF ( ILYEST.EQ.0 ) THEN
              I_NB_SAT_OUT = I_NB_SAT_OUT + 1
              IF ( I_NB_SAT_OUT.LE.10 ) THEN
                CLSATOUT(I_NB_SAT_OUT)  = CLINDIC(8:10)
                INBSATOUT(I_NB_SAT_OUT) = 1
              ENDIF
            ELSE IF ( ILYEST.LE.10 ) THEN
              INBSATOUT(ILYEST) = INBSATOUT(ILYEST) + 1
            ENDIF
            CYCLE OBS_BCLE
          ENDIF
          ICODPROD = IINDIC / 100
          IF ( ICODPROD.GE.0 .AND. ICODPROD.LE.9 )
     &      INOSAT = ICMASAT(ICODPROD)
          IF ( INOSAT.EQ.60 ) THEN
            IF ( CLINDIC(9:10).EQ.'52' ) THEN
              I252 = I252 + 1
!             IF ( MOD(I252,4).NE.1 ) CYCLE OBS_BCLE
            ELSE IF ( CLINDIC(9:10).EQ.'53' ) THEN
              I253 = I253 + 1
!             IF ( MOD(I253,4).NE.1 ) CYCLE OBS_BCLE
            ELSE IF ( CLINDIC(9:10).EQ.'54' ) THEN
              I254 = I254 + 1
!             IF ( MOD(I254,4).NE.1 ) CYCLE OBS_BCLE
            ENDIF
          ENDIF
          ILYENA = 0
          DO JSB=1,INBSB
            IF ( CLINDIC(8:10).EQ.CLNOSAT(JSB) ) ILYENA = JSB
          ENDDO
          IF ( ILYENA.EQ.0 ) THEN
            INBSB          = INBSB + 1
            IF ( INBSB.GT.7 ) INBSB = 8
            CLNOSAT(INBSB) = CLINDIC(8:10)
            INBMSB(INBSB)  = INBMSB(INBSB) + 1
          ELSE
            INBMSB(ILYENA) = INBMSB(ILYENA) + 1
          ENDIF
        ELSE
          CYCLE OBS_BCLE
        ENDIF

        IZERO = 0
        CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,INOSAT,
     &                    IZERO,IZERO,IMETMES,ZLAT,IOCH)

        IDAT = NINT( Z_DONNEES( 9,JO) ) * 10000  +
     &         NINT( Z_DONNEES(10,JO) ) * 100    +
     &         NINT( Z_DONNEES(11,JO) )
        IETM = NINT( Z_DONNEES(12,JO) ) * 10000  +
     &         NINT( Z_DONNEES(13,JO) ) * 100

        IF ( I_CQ_BDM(14,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(14,JO))
        IF ( I_CQ_BDM(15,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(15,JO))
        IF ( I_CQ_BDM( 9,JO).NE.NABSI .AND. I_CQ_BDM(10,JO).NE.NABSI
     &       .AND. I_CQ_BDM(11,JO).NE.NABSI )
     &    ICQDAT = MAX0( INCQ(I_CQ_BDM( 9,JO)) ,
     &                   MAX0( INCQ(I_CQ_BDM(10,JO)) ,
     &                         INCQ(I_CQ_BDM(11,JO)) ) )
        IF ( I_CQ_BDM(12,JO).NE.NABSI .AND. I_CQ_BDM(13,JO).NE.NABSI )
     &     ICQETM = MAX0(INCQ(I_CQ_BDM(12,JO)),INCQ(I_CQ_BDM(13,JO)))
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT

        IF ( Z_DONNEES(7,JO).NE.RABSI )
     &     ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

        IF ( Z_DONNEES(3,JO).NE.RABSI ) THEN
          IF ( ISTD.NE.NABSI ) THEN
            ISTD = ISTD + INT(Z_DONNEES(3,JO)+REPSILON)*1000
          ELSE
            ISTD = INT(Z_DONNEES(3,JO)+REPSILON) * 1000
          ENDIF
        ENDIF

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres

        ZPRESS = Z_DONNEES(16,JO)
        ICQCV = 3
        ICQPA = 3
        IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQCV = I_CQ_BDM(16,JO)
        IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPA = I_CQ_BDM(18,JO)
        INBP = 0

!  direction et force du vent

        IF ( Z_DONNEES(18,JO).NE.RABSI .AND.
     &       Z_DONNEES(19,JO).NE.RABSI .AND.
     &       Z_DONNEES(18,JO).NE.400.  .AND.
     &       I_CQ_BDM(18,JO).NE.2      .AND.
     &       I_CQ_BDM(19,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(1)
          ZPOB(INBP) = ZPRESS
          ZPRL(INBP) = Z_DONNEES(19,JO)
          ZVAR(INBP) = Z_DONNEES(18,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

!  Impressions
!  -----------

      ITOT = 0
      DO J=1,8
        ITOT = ITOT + INBMSB(J)
      ENDDO

      IF ( ITOT.GT.0 ) THEN
        WRITE (NULOUT,301)
        DO J=1,8
          IF ( CLNOSAT(J).EQ.'052' ) THEN
            CLIDSB = ' Meteosat-5 '
          ELSE IF ( CLNOSAT(J).EQ.'053' ) THEN
            CLIDSB = ' Meteosat-6 '
          ELSE IF ( CLNOSAT(J).EQ.'054' ) THEN
            CLIDSB = ' Meteosat-7 '
          ELSE IF ( CLNOSAT(J).EQ.'252' ) THEN
            CLIDSB = ' GOES-8     '
          ELSE IF ( CLNOSAT(J).EQ.'253' ) THEN
            CLIDSB = ' GOES-9     '
          ELSE IF ( CLNOSAT(J).EQ.'254' ) THEN
            CLIDSB = ' GOES-10    '
          ELSE IF ( CLNOSAT(J).EQ.'152' ) THEN
            CLIDSB = ' GMS-5      '
          ELSE IF ( CLNOSAT(J).EQ.'420' ) THEN
            CLIDSB = ' Indsat     '
          ELSE
            CLIDSB = ' autre      '
          ENDIF
          IF ( INBMSB(J).GT.0 )
     &      WRITE (NULOUT,302) CLIDSB,CLNOSAT(J),INBMSB(J)
        ENDDO
        WRITE (NULOUT,303)
      ENDIF
      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,304) CLSATOUT,CLNBSATOUT

 301  FORMAT(/,4X,' Extraction des messages SATOB ',/,5X,29('-'),/)
 302  FORMAT(2X,A12,2X,A3,5X,I5)
 303  FORMAT(//)
 304  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))

!-----------------------------------------------------------------------

      RETURN
      END
