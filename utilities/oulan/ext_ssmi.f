      SUBROUTINE EXT_SSMI(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     &                    PLATN,PLATS,PLONO,PLONE,KNBSAT,KPLEIN)
!-----------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"


      PARAMETER ( JP_NBX_PAR = 12      , JP_DIM_STRUCT = 84 * 64      )
      PARAMETER ( JP_NBX_TB  =  7      )

      CHARACTER  CLLAT            * 12 , CLLON                     * 12
      CHARACTER  CDTYPM           * 10 , CL_NULL                   *  5

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_AUTORISATION           * 30
      CHARACTER  CL_DONNEES(JP_DIM_STRUCT,KNBMESS) * 80
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(JP_DIM_STRUCT,KNBMESS)
      INTEGER    KNBSAT(4)
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER CLINDIC*12,CLSATOUT(10)*3,CLNBSATOUT(10)*6
      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER   INCQ(0:3),INBSATOUT(10)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

#include "oulan_yombitu.h"

      CL_NULL  = 'NULL'//CHAR(0)

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      IZERO   = 0
      ICQUN   = 1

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

      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS
      I_NB_MESS_DEM       = KNBMECR

      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE

      DO J2=1,KNBMESS
        DO J1=1,5
          CL_DONNEES(J1,J2) = '                              '//
     &      '                                                     '
        ENDDO
        DO J1=1,JP_DIM_STRUCT
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO

      KNBMECR = 0
      KPLEIN  = 0

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                       CL_MAX_DATE , CL_AUTORISATION ,
     &                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                       CL_NULL , I_NB_PARAM , Z_DONNEES ,
     &                       CL_DONNEES , CL_NULL , I_TYPE_SORTIE ,
     &                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                       DL_MIN_LON , DL_MAX_LON , CL_NULL ,
     &                       I_NBRE_STAT , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     &     I_CODE_RETOUR_EXT.NE.1       ) THEN
         PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101     FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &          ' I_CODE_RETOUR_EXT = ',I2,/)
         RETURN
      ENDIF

      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      BOUCLE_PAQUET: DO JOP=1,I_NB_MESS
        IFIN = 64
        IYET = I_NB_MESS_DEM - (JOP-1)*64
        IF ( IYET.LT.64 ) IFIN = IYET
        BOUCLE_MESSAGE: DO JO=1,IFIN
          IF ( LSSMIECH ) THEN
            INOL = MOD( JOP , NSSMISAUT )
            INOC = MOD( JO  , NSSMISAUT )
            IF ( INOL*INOC.NE.1 ) CYCLE BOUCLE_MESSAGE
          ENDIF
          JOD     = (JO-1)*84
          IF ( NINT(Z_DONNEES(JOD+19,JOP)).NE.5 ) CYCLE BOUCLE_MESSAGE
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

          IOTP = NSATEM
          ZLAT = Z_DONNEES(JOD+17,JOP)
          ZLON = Z_DONNEES(JOD+18,JOP)
          IF ( I_CQ_BDM(JOD+17,JOP).EQ.2 .OR.
     &         I_CQ_BDM(JOD+18,JOP).EQ.2 ) CYCLE BOUCLE_MESSAGE
          WRITE (CLLAT(2:11),'(F10.5)') ZLAT
          WRITE (CLLON(2:11),'(F10.5)') ZLON

          CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,IZERO,
     &                      IZERO,IZERO,IZERO,ZLAT,IOCH)

          IDAT = NINT( Z_DONNEES(JOD+11,JOP) ) * 10000  +
     &           NINT( Z_DONNEES(JOD+12,JOP) ) * 100    +
     &           NINT( Z_DONNEES(JOD+13,JOP) )
          IETM = NINT( Z_DONNEES(JOD+14,JOP) ) * 10000  +
     &           NINT( Z_DONNEES(JOD+15,JOP) ) * 100    +
     &           NINT( Z_DONNEES(JOD+16,JOP) )

! identifiant satellite :  F13 --> 246
!                          F14 --> 247
!                          F15 --> 248
! temporairement, F15 est force a 247 pour homogeneite avec le CEPMMT (!!)

          IINDIC = 0
          IF ( Z_DONNEES(JOD+2,JOP).NE.RABSI ) THEN
            IF ( NINT(Z_DONNEES(JOD+2,JOP)).EQ.13 ) THEN
              CLINDIC(8:10) = '246'
              KNBSAT(1)     = KNBSAT(1) + 1
              IINDIC        = 246
            ELSE IF ( NINT(Z_DONNEES(JOD+2,JOP)).EQ.14 ) THEN
              CLINDIC(8:10) = '247'
              KNBSAT(2)     = KNBSAT(2) + 1
              IINDIC        = 247
            ELSE IF ( NINT(Z_DONNEES(JOD+2,JOP)).EQ.15 ) THEN
              CLINDIC(8:10) = '248'
              KNBSAT(3)     = KNBSAT(3) + 1
              IINDIC        = 248
            ELSE
              CLINDIC(8:10) = '250'
              KNBSAT(4)     = KNBSAT(4) + 1
              IINDIC        = 250
            ENDIF
            ILPREND = 0
            DO JSAT=1,MNBSATSEL(N_SSMI)
              IF ( IINDIC.EQ.MNOSATSEL(N_SSMI,JSAT) ) ILPREND = 1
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
              CYCLE BOUCLE_MESSAGE
            ENDIF
          ELSE
            CYCLE BOUCLE_MESSAGE
          ENDIF

          IF ( I_CQ_BDM(JOD+17,JOP).NE.NABSI )
     &      ICQLAT = INCQ(I_CQ_BDM(JOD+17,JOP))
          IF ( I_CQ_BDM(JOD+18,JOP).NE.NABSI )
     &      ICQLON = INCQ(I_CQ_BDM(JOD+18,JOP))
          IF ( I_CQ_BDM(JOD+11,JOP).NE.NABSI .AND.
     &         I_CQ_BDM(JOD+12,JOP).NE.NABSI .AND.
     &         I_CQ_BDM(JOD+13,JOP).NE.NABSI )
     &       ICQDAT = MAX0( INCQ(I_CQ_BDM(JOD+11,JOP)) ,
     &                      MAX0( INCQ(I_CQ_BDM(JOD+12,JOP)) ,
     &                            INCQ(I_CQ_BDM(JOD+13,JOP)) ) )
          IF ( I_CQ_BDM(JOD+14,JOP).NE.NABSI .AND.
     &         I_CQ_BDM(JOD+15,JOP).NE.NABSI .AND.
     &         I_CQ_BDM(JOD+16,JOP).NE.NABSI )
     &       ICQETM = MAX0( INCQ(I_CQ_BDM(JOD+14,JOP)) ,
     &                      MAX0( INCQ(I_CQ_BDM(JOD+15,JOP)) ,
     &                            INCQ(I_CQ_BDM(JOD+16,JOP)) ) )
          IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &           ICQLAT

          IF ( Z_DONNEES(JOD+6,JOP).NE.RABSI )
     &      ISTD = INT(Z_DONNEES(JOD+6,JOP)+REPSILON)

!  informations auxiliaires

! info 1  NCMORNO : numero de l'orbite
!         NCMSLNO : numero de la ligne de balayage
!         NCMPNAS : position sur la fauchee

          IVNM(1) = NVNUMB(59)
          IF ( Z_DONNEES(JOD+8,JOP).NE.RABSI )
     &      ZPOB(1) = Z_DONNEES(JOD+8,JOP)  
          IF ( Z_DONNEES(JOD+9,JOP).NE.RABSI )
     &      ZPRL(1) = Z_DONNEES(JOD+9,JOP)
          IF ( Z_DONNEES(JOD+10,JOP).NE.RABSI )
     &      ZVAR(1) = Z_DONNEES(JOD+10,JOP)

! info 2  NCMTOS  : type de surface
!         NCMVSG  : signification verticale
!         NCMZAN  : angle au zenith

          IVNM(2) = NVNUMB(59)
          IF ( Z_DONNEES(JOD+19,JOP).NE.RABSI )
     &      ZPOB(2) = Z_DONNEES(JOD+19,JOP)
          IF ( Z_DONNEES(JOD+20,JOP).NE.RABSI )
     &      ZPRL(2) = Z_DONNEES(JOD+20,JOP)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

          INBP  = 2
          ICQCV = 3

!  temperatures de brillance

          DO JTB=1,JP_NBX_TB
            IPTB = JOD + 20 + JTB
            IF ( Z_DONNEES(IPTB,JOP).NE.RABSI .AND.
     &           I_CQ_BDM(IPTB,JOP).NE.2            ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(50)
              ZPOB(INBP) = FLOAT(JTB)
              ZPRL(INBP) = RABSO
              ZVAR(INBP) = Z_DONNEES(IPTB,JOP)
              ICQPA      = 3
              IF ( I_CQ_BDM(IPTB,JOP).NE.NABSI )
     &          ICQPA = I_CQ_BDM(IPTB,JOP)
              IFLG(INBP) = 0
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
          ENDDO

!  preparation des wagons pour le contenu en eau precipitable,
!                              l'intensit≈ du vent de surface,
!                              l'eau liquide nuageuse.

          IF ( INBP.GT.2 ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(6)
            ICQPA      = 3
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(49)
            ICQPA      = 3
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(60)
            ICQPA      = 3
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
          ENDIF

          INLV = INBP
          IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

          IF ( INBP.GT.2 ) THEN
            WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                       IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                       (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                       IFLG(J),J=1,INBP)
            KNBMECR = KNBMECR + 1
            KNBWAG  = KNBWAG + 1
          ENDIF
        ENDDO BOUCLE_MESSAGE

      ENDDO BOUCLE_PAQUET

      IF ( KNBMECR.EQ.I_NB_MESS_DEM ) KPLEIN = KNBMECR

!-----------------------------------------------------------------------

!  Impressions
!  -----------

      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,201) CLSATOUT,CLNBSATOUT
 201  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))
!-----------------------------------------------------------------------

      RETURN
      END
