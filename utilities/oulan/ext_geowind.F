      SUBROUTINE EXT_GEOWIND(KNBSATSEL,KNOSATSEL,KNBMESS,KNBMECR,CDTYPM,
     &                       KNBWAG,PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      PARAMETER ( JP_NBX_PAR = 3        , JP_DIM_STRUCT = 146          )
      PARAMETER ( JP_NBX_SAT = 10       , JP_NB_TYP_MES = 5            )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10 , CL_NULL                 *    5

      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS            *   20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE             *   14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)       *   15
      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(5,KNBMESS)   *   80
      CHARACTER  CL_FROM          *   1 , CL_ORDER                *    1
      CHARACTER  CL_BASE          *   1 , CL_WHERE                * 1023
      CHARACTER  CL_AUTORISATION  *  30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      INTEGER    I_CQ_BDM(JP_DIM_STRUCT,KNBMESS)
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)

      INTEGER    KNOSATSEL(KNBSATSEL)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC*12,CLIDSB*12,CLNOSAT(8)*3
      CHARACTER  CLSATOUT(10)*3,CLNBSATOUT(10)*6,CL_IMP*40
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      INTEGER    INBMSB(8),INBSATOUT(10)
      INTEGER    I_NB_MTYP(JP_NBX_SAT,JP_NB_TYP_MES)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)


#include "oulan_yombitu.h"

      KNBMECR      = 0
      KPLEIN       = 0

      CL_NULL      = 'NULL'//CHAR(0)

      CLNOSAT      = '   '
      INBMSB       = 0
      INBSB        = 0
      INCQ(0)      = 0
      INCQ(1)      = 2
      INCQ(2)      = 3
      INCQ(3)      = 1
      IZERO        = 0
      ICQUN        = 1
      CLNBSATOUT   = '      '
      CLSATOUT     = '   '
      CL_IMP       = '                                        '
      INBSATOUT    = 0
      I_NB_SAT_OUT = 0
      I_NB_MTYP    = 0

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

      CL_WHERE            = ' '
      CL_FROM             = '?'
      CL_ORDER            = '?'
      CL_BASE             = 'Y'

      CL_WHERE(1:22) = ' AND LLTBUFR_VAL IN ('''
      ID  = 22
      IDP = 0
      DO J=1,KNBSATSEL
        IF ( KNOSATSEL(J).GE.100 ) THEN
          WRITE (CL_WHERE(ID+1:ID+3),'(I3)') KNOSATSEL(J)
          CL_IMP(IDP+1:IDP+3) = CL_WHERE(ID+1:ID+3)
          IF ( J.LT.KNBSATSEL ) THEN
            CL_WHERE(ID+4:ID+6) = ''','''
            ID  = ID + 6
            IDP = IDP + 4
          ELSE
            CL_WHERE(ID+4:ID+5) = ''')'
          ENDIF
        ELSE
          WRITE (CL_WHERE(ID+1:ID+2),'(I2)') KNOSATSEL(J)
          CL_IMP(IDP+1:IDP+2) = CL_WHERE(ID+1:ID+2)
          IF ( J.LT.KNBSATSEL ) THEN
            CL_WHERE(ID+3:ID+5) = ''','''
            ID  = ID + 5
            IDP = IDP + 3
          ELSE
            CL_WHERE(ID+3:ID+4) = ''')'
          ENDIF
        ENDIF
      ENDDO

      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS

      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE

      CL_DONNEES          = ' '
      Z_DONNEES           = RABSI
      I_CQ_BDM            = NABSI

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

!     CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
!    &                       CL_MAX_DATE , CL_AUTORISATION ,
!    &                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
!    &                       CL_NULL , I_NB_PARAM , Z_DONNEES ,
!    &                       CL_DONNEES , CL_NULL , I_TYPE_SORTIE ,
!    &                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
!    &                       DL_MIN_LON , DL_MAX_LON , CL_NULL ,
!    &                       I_NBRE_STAT , I_CODE_RETOUR_EXT )

      CALL RDLLTDOMCLAUSE( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                     CL_MAX_DATE , CL_AUTORISATION ,
     &                     CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                     CL_NULL , I_NB_PARAM , Z_DONNEES ,
     &                     CL_DONNEES , CL_NULL , I_TYPE_SORTIE ,
     &                     I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                     DL_MIN_LON , DL_MAX_LON , CL_NULL ,
     &                     I_NBRE_STAT , CL_FROM , CL_WHERE ,
     &                     CL_ORDER , CL_BASE , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     &     I_CODE_RETOUR_EXT.NE.1       ) THEN
        PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      OBS_BCLE: DO JO=1,I_NB_MESS

!--------------------------------------------------------------------------

!  Terminologie EUMETSAT
!   ELW   Expanded Low resolution cloud motion Winds
!   HRV   High Resolution Visible Winds
!   HWW   High resolution Water Vapor Winds
!   WVW   clear sky Water Vapor Winds
!  Terminologie Toufesque
!   MVW   mixed (cloud and clear) sky Water Vapor Winds
!  Terminologie Oulan (comptage ITYPMESS)
!    IR   Infra-Red Winds
!   VIS   Visible Winds
!  CLVW   Cloudy water Vapor Winds
!  CSVW   Clear Sky water Vapor Winds
!   MVW   Mixed (clear sky and cloudy) Vapor Winds

!  Terminologie Bufr OMM
!  methode de calcul      canal associe :
!     du vent :
!  ------------------     -------------------------
!       1                 Infra-Red
!
!       2                 Visible
!
!       3                 Cloud Water Vapor
!
!       4                 Combination of channels
!
!       5                 Clear-Sky Water Vapor
!
!       6                 Ozone channel
!
!       7                 Cloud and Clear-Sky Water Vapor
!
!  type de message                       ELW     HRV     HWW     WVW    MVW
!                            ----------------------------------------------
!  sous type message           6                  2       3 
!                             87        1-2-3                     5
!                             10          1       2       3       5
!                              0         1-2                             7  
!
!  type traite par satellite
!
!         satellite         sous-types de messages      methode de calcul
!
!    052  Meteosat 5                  87                1  5
!                                      6                2  3
!
!    054  Meteosat 7                  87                1  5
!                                      6                2  3
!
!    055  Meteosat 8 (MSG)            10                1  2  3  5
!
!    254  GOES 10                     87                1  2  3  5
!
!    256  GOES 12                     87                1  2  3  5
!
!    253  GOES 9                       0                1  2  7

!  comptage (ITYPMES) :
!    IR --> 1   VIS --> 2   CLVW --> 3   CSVW --> 4   MVW --> 5

        IF ( Z_DONNEES(21,JO).EQ.RABSI .OR. Z_DONNEES(22,JO).EQ.RABSI
     &       .OR. Z_DONNEES(110,JO).EQ.RABSI ) CYCLE OBS_BCLE
        IF ( LCUTOFF .AND. 
     &       CL_DONNEES(1,JO)(1:14).GT.CDATFIN(4) ) CYCLE OBS_BCLE

!  on ne selectionne que sur le canal (ou methode de calcul)
!  attention si donnees en haute et basse resolution d'un meme satellite,
!  pas de distinction.
!  voir alors avec le sous-type Z_DONNEES(110,JO)
        IF ( Z_DONNEES(21,JO).EQ.1 ) THEN
           IF ( .NOT.L_GW_IR ) CYCLE OBS_BCLE
           ITYPMES = 1
        ELSE IF ( Z_DONNEES(21,JO).EQ.2 ) THEN
           IF ( .NOT.L_GW_VIS ) CYCLE OBS_BCLE
           ITYPMES = 2
        ELSE IF ( Z_DONNEES(21,JO).EQ.3 ) THEN
           IF ( .NOT.L_GW_CLVW ) CYCLE OBS_BCLE
           ITYPMES = 3
        ELSE IF ( Z_DONNEES(21,JO).EQ.5 ) THEN
           IF ( .NOT.L_GW_CSVW ) CYCLE OBS_BCLE
           ITYPMES = 4
        ELSE IF ( Z_DONNEES(21,JO).EQ.7 ) THEN
           IF ( .NOT.L_GW_MVW ) CYCLE OBS_BCLE
           ITYPMES = 5
        ELSE
          CYCLE OBS_BCLE
        ENDIF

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
        CLINDIC = '            '
        CLLAT   = '            '
        CLLON   = '            '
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
        ZLAT = Z_DONNEES(18,JO)
        ZLON = Z_DONNEES(19,JO)
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH    = 0
        IMETMES = 0


!   origine        --------- BDM ---------           CMAFOC
!                 I1I2I2  ->  I6I6I6 F3F3F3        OCH   SID
!  ---------------------------------------------------------------------------
!   Meteosat-5      005         052    254         254   052     Europe
!   Meteosat-6      006         053    254         254   053     Europe
!   Meteosat-7      007         054    254         254   054     Europe
!   Meteosat-8      008         055    254         254   055     Europe
!   GMS-5           105         152     34          34   152     Japon
!   GOES-9          253         253      7           7   253     Japon
!   GOES-8        221/252       252      7           7   252     Etats-Unis
!   GOES-10         254         254      7           7   254     Etats-Unis
!   GOES-12         256         256      7           7   256     Etats-Unis
!   Indsat          420                                  420     Inde

        IF ( Z_DONNEES(2,JO).NE.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(2,JO) )
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          ILPREND = 0
          DO JSAT=1,KNBSATSEL
            IF ( IINDIC.EQ.KNOSATSEL(JSAT) ) ILPREND = 1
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
          ICODPROD = NINT( Z_DONNEES(3,JO) )
          ILYENA = 0
          DO JSB=1,INBSB
            IF ( CLINDIC(8:10).EQ.CLNOSAT(JSB) ) ILYENA = JSB
          ENDDO
          IF ( ILYENA.EQ.0 ) THEN
            INBSB          = INBSB + 1
            IF ( INBSB.GT.7 ) INBSB = 8
            CLNOSAT(INBSB) = CLINDIC(8:10)
            INBMSB(INBSB)  = INBMSB(INBSB) + 1
            I_NB_MTYP(INBSB,ITYPMES) = I_NB_MTYP(INBSB,ITYPMES) + 1
          ELSE
            INBMSB(ILYENA) = INBMSB(ILYENA) + 1
            I_NB_MTYP(ILYENA,ITYPMES) = I_NB_MTYP(ILYENA,ITYPMES) + 1
          ENDIF
        ELSE
          CYCLE OBS_BCLE
        ENDIF

        IMETMES = NINT(Z_DONNEES(21,JO))
        ISTPMES = NINT(Z_DONNEES(110,JO))
        CALL OULAN_CAROBS(IOTP,CDTYPM,ICODPROD,IMETMES,ISTPMES,ZLAT,
     &                    IOCH)

        IDAT = NINT( Z_DONNEES(12,JO) ) * 10000  +
     &         NINT( Z_DONNEES(13,JO) ) * 100    +
     &         NINT( Z_DONNEES(14,JO) )
        IETM = NINT( Z_DONNEES(15,JO) ) * 10000  +
     &         NINT( Z_DONNEES(16,JO) ) * 100    +
     &         NINT( Z_DONNEES(17,JO) )

        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT

        IF ( Z_DONNEES(10,JO).NE.RABSI )
     &     ISTD = INT(Z_DONNEES(10,JO)+REPSILON)

!  information auxiliaire

! indice de qualite, flag et seuil d'acceptance pour controle AVEC
! ebauche.
! le triplet est pris sur le parametre dd (renseigne par tous les 
! producteurs).
! et instrument utilise pour le traitement des donnees (dans IFLG)
! indice de qualite et seuil compris entre 0. et 100. pour algorithme 
! utilise MPEF.
! flag d'acceptance entre 0. et 5. (15 valeur manquante donne RABSO).

        IVNM(1) = NVNUMB(59)

! ordre indice qualite et seuil d'acceptance inverse suivant producteur 
! pour phasage avec CEP
        IF (ICODPROD == 254) THEN
! EUMETSAT
           IF ( Z_DONNEES(114,JO).GE. 0. .AND.
     &          Z_DONNEES(114,JO).LE. 100.) ZPOB(1) = Z_DONNEES(114,JO)  
           IF ( Z_DONNEES(120,JO).GE. 0. .AND.
     &          Z_DONNEES(120,JO).LE. 5. )   ZPRL(1) = Z_DONNEES(120,JO)
           IF ( Z_DONNEES(126,JO).GE. 0. .AND.
     &          Z_DONNEES(126,JO).LE. 100.) ZVAR(1) = Z_DONNEES(126,JO)
        ELSEIF (ICODPROD == 160) THEN
! NESDIS
           IF ( Z_DONNEES(126,JO).GE. 0. .AND.
     &          Z_DONNEES(126,JO).LE. 100. ) ZPOB(1) = Z_DONNEES(126,JO)
           IF ( Z_DONNEES(120,JO).GE. 0. .AND.
     &          Z_DONNEES(120,JO).LE. 5. )   ZPRL(1) = Z_DONNEES(120,JO)
           IF ( Z_DONNEES(114,JO).GE. 0. .AND.
     &          Z_DONNEES(114,JO).LE. 100. ) ZVAR(1) = Z_DONNEES(114,JO)
        ELSEIF (ICODPROD == 34) THEN
! TOKYO
           IF ( Z_DONNEES(126,JO).GE. 0. .AND.
     &          Z_DONNEES(126,JO).LE. 100. ) ZPOB(1) = Z_DONNEES(126,JO)
           IF ( Z_DONNEES(120,JO).GE. 0. .AND.
     &          Z_DONNEES(120,JO).LE. 5. )   ZPRL(1) = Z_DONNEES(120,JO)
           IF ( Z_DONNEES(114,JO).GE. 0. .AND.
     &          Z_DONNEES(114,JO).LE. 100. ) ZVAR(1) = Z_DONNEES(114,JO)
        ENDIF
! attention, si producteur non prevu :
! ZPOB, ZPRL, ZVAR = RABSO par defaut

!       IF ( Z_DONNEES( 20,JO).NE.RABSI ) IFLG(1) = Z_DONNEES( 20,JO)
! pour encore phasage avec le CEP, on duplique ICODPROD dans IFLG(1)
! au lieu de instrument, inutile dans Arpege
        IFLG(1) = ICODPROD

! partie commentaire ---------------------------------------------------
! indice de qualite, flag et seuil d'acceptance pour controle SANS
! ebauche.
! le triplet est pris sur le parametre dd (renseigne par tous les 
! producteurs).
! et instrument utilise pour le traitement des donnees (dans IFLG)
! indice de qualite et seuil compris entre 0. et 100. pour algorithme 
! utilise MPEF.
! flag d'acceptance entre 0. et 5. (15 valeur manquante donne RABSO).
!
!       IVNM(2) = NVNUMB(59)
!
! ordre indice qualite et seuil d'acceptance inverse suivant producteur 
! pour phasage avec CEP

!       IF (ICODPROD == 254) THEN
! EUMETSAT
!          IF ( Z_DONNEES(132,JO).GE. 0. .AND.
!    &          Z_DONNEES(132,JO).LE. 100. ) ZPOB(2) = Z_DONNEES(132,JO)
!          IF ( Z_DONNEES(138,JO).GE. 0. .AND.
!    &          Z_DONNEES(138,JO).LE. 5. ) ZPRL(2) = Z_DONNEES(138,JO)
!          IF ( Z_DONNEES(144,JO).GE. 0. .AND.
!    &          Z_DONNEES(144,JO).LE. 100. ) ZVAR(2) = Z_DONNEES(144,JO)
!       ELSEIF (ICODPROD == 160) THEN
! NESDIS
!          IF ( Z_DONNEES(144,JO).GE. 0. .AND.
!    &          Z_DONNEES(144,JO).LE. 100. ) ZPOB(2) = Z_DONNEES(144,JO)
!          IF ( Z_DONNEES(138,JO).GE. 0. .AND.
!    &          Z_DONNEES(138,JO).LE. 5. ) ZPRL(2) = Z_DONNEES(138,JO)
!          IF ( Z_DONNEES(132,JO).GE. 0. .AND.
!    &          Z_DONNEES(132,JO).LE. 100. ) ZVAR(2) = Z_DONNEES(132,JO)
!       ELSEIF (ICODPROD == 34) THEN
! TOKYO
!          IF ( Z_DONNEES(144,JO).GE. 0. .AND.
!    &          Z_DONNEES(144,JO).LE. 100. ) ZPOB(2) = Z_DONNEES(144,JO)
!          IF ( Z_DONNEES(138,JO).GE. 0. .AND.
!    &          Z_DONNEES(138,JO).LE. 5. ) ZPRL(2) = Z_DONNEES(138,JO)
!          IF ( Z_DONNEES(132,JO).GE. 0. .AND.
!    &          Z_DONNEES(132,JO).LE. 100. ) ZVAR(2) = Z_DONNEES(132,JO)
!       ENDIF
! attention, si producteur non prevu :
! ZPOB, ZPRL, ZVAR = RABSO par defaut
! fin partie commentaire------------------------------------------------

        INBP = 1
!       INBP = 2 ? si on transfere le triplet controle sans ebauche
! 2 groupes optionnel loco possibles ?
! attention, a priori rien prevu apres dans BATOR. Jamais teste.

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

        ZPRESS = Z_DONNEES(22,JO)
        ICQCV  = 3
        ICQPA  = 3

!  direction et force du vent

        IF ( Z_DONNEES(23,JO).NE.RABSI .AND.
     &       Z_DONNEES(24,JO).NE.RABSI .AND.
     &       Z_DONNEES(23,JO).NE.400.        ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(1)
          ZPOB(INBP) = ZPRESS
          ZPRL(INBP) = Z_DONNEES(24,JO)
          ZVAR(INBP) = Z_DONNEES(23,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.1 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + INBP
          IF ( L_GEOPOINTS ) 
     &      WRITE (NULGEO,'(F11.5,F11.5,I5)') ZLON,ZLAT,IINDIC
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

!  Impressions
!  -----------

      WRITE (NULOUT,301) KNBSATSEL,CL_IMP,KNBMESS

      ITOT = 0
      DO J=1,8
        ITOT = ITOT + INBMSB(J)
      ENDDO

      IF ( ITOT.GT.0 ) THEN
        DO J=1,8
          IF ( CLNOSAT(J).EQ.'052' ) THEN
            CLIDSB = ' Meteosat-5 '
          ELSE IF ( CLNOSAT(J).EQ.'053' ) THEN
            CLIDSB = ' Meteosat-6 '
          ELSE IF ( CLNOSAT(J).EQ.'054' ) THEN
            CLIDSB = ' Meteosat-7 '
          ELSE IF ( CLNOSAT(J).EQ.'055' ) THEN
            CLIDSB = ' Meteosat-8 '
          ELSE IF ( CLNOSAT(J).EQ.'252' ) THEN
            CLIDSB = ' GOES-8     '
          ELSE IF ( CLNOSAT(J).EQ.'253' ) THEN
            CLIDSB = ' GOES-9     '
          ELSE IF ( CLNOSAT(J).EQ.'254' ) THEN
            CLIDSB = ' GOES-10    '
          ELSE IF ( CLNOSAT(J).EQ.'256' ) THEN
            CLIDSB = ' GOES-12    '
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
      WRITE (NULOUT,305)
      DO J=1,10
        IF ( I_NB_MTYP(J,1)+I_NB_MTYP(J,2)+
     &       I_NB_MTYP(J,3)+I_NB_MTYP(J,4).GT.0 )
     &    WRITE (NULOUT,306) CLNOSAT(J),I_NB_MTYP(J,1),I_NB_MTYP(J,2),
     &          I_NB_MTYP(J,3),I_NB_MTYP(J,4),I_NB_MTYP(J,5)
      ENDDO

 301  FORMAT(/,4X,' Extraction des messages GEOWIND ',/,5X,31('-'),//,
     &       ' nombre de satellites demandes  : ',I2,/,
     &       ' numeros des satellites         : ',A40,/,
     &       ' nombre de messages demandes    : ',I6,/)
 302  FORMAT(2X,A12,2X,A3,3X,I7)
 303  FORMAT(/)
 304  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))
 305  FORMAT(' Infra-Red cloud motion winds                      IR ',/,
     &       ' VISible cloud motion winds                       VIS ',/,
     &       ' CLoudy water Vapor Winds                        CLVW ',/,
     &       ' Clear Sky wator Vapor Winds                     CSVW ',/,
     &       ' Mixed (cloud and clear) sky wator Vapor Winds    MVW ',
     &       //,' satellites ',9X,'IR',5X,'VIS',5X,'CLVW',5X,'CSVW',5X,
     &       'MVW',/)
 306  FORMAT(5X,A3,8X,5I8)

!-----------------------------------------------------------------------

      RETURN
      END
