      SUBROUTINE EXT_AIRSBT(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     &                      PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      PARAMETER ( JP_NBX_PAR = 346      , JP_DIM_STRUCT = 1476        )

      CHARACTER  CLLAT            *  12 , CLLON                  *   12
      CHARACTER  CDTYPM           *  10
      CHARACTER  CL_NULL          *   5

      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS           *   20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE            *   14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)      *   15
      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(5,KNBMESS)  *   80
      CHARACTER  CL_AUTORISATION  *  30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER CLINDIC*12,CLSATOUT(10)*3,CLNBSATOUT(10)*6
      CHARACTER CLSATECH(10)*3,CLNBSATECH(10)*6,CLPROD*9,CLSOUL*9
      INTEGER   INBSATOUT(10),INBSATECH(10)
      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER   INCQ(0:3),INOSAT(30),INBSAT(30)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

#include "oulan_yombitu.h"

      CL_NULL  = 'NULL'//CHAR(0)

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      IZERO     = 0
      ICQUN     = 1
      INUMST    = 0
      INBEXTOT  = 0
      INBRETOT  = 0

      DO J=1,30
        INOSAT(J) = 0
        INBSAT(J) = 0
      ENDDO

      DO J=1,10
        CLNBSATOUT(J) = '      '
        CLSATOUT(J)   = '   '
        INBSATOUT(J)  = 0
      ENDDO

      I_NB_SAT_OUT = 0

      KNBMECR = 0
      KPLEIN  = 0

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

      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE

      CL_DONNEES          = ' '
      Z_DONNEES           = RABSI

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
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

! 1476 valeurs pour 1 message ( 324 AIRS, 15 AMSU-A et 4 HSB )
        
      BOUCLE_MESSAGE: DO JO=1,I_NB_MESS
        IF ( LCUTOFF .AND. 
     &       CL_DONNEES(1,JO)(1:14).GT.CDATFIN(4) ) CYCLE BOUCLE_MESSAGE
        INBEXTOT = INBEXTOT + 1

        IRLN      = NABSO
        IOTP      = NABSO
        IOCH      = NABSO
        ZLAT      = RABSO
        ZLON      = RABSO
        IDAT      = NABSO
        IETM      = NABSO
        ZALT      = RABSO
        INLV      = NABSO
        IRFL      = 11111
        ISTD      = 0
        CLINDIC   = 12H '        '
        CLLAT     = 12H
        CLLON     = 12H
        ICQLAT    = 1
        ICQLON    = 1
        ICQDAT    = 1
        ICQETM    = 1
        ICQALT    = 1
        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IF ( Z_DONNEES(16,JO).EQ.RABSI .OR. Z_DONNEES(17,JO).EQ.RABSI ) 
     &    CYCLE BOUCLE_MESSAGE
        IOTP = NSATEM
        ZLAT = Z_DONNEES(16,JO)
        ZLON = Z_DONNEES(17,JO)
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        ICODPRO = NINT(Z_DONNEES(3,JO))
        IF ( ICODPRO.NE.160 ) CYCLE BOUCLE_MESSAGE

        CALL OULAN_CAROBS(IOTP,CDTYPM,ICODPRO,IZERO,IZERO,ZLAT,IOCH)

        IDAT = NINT( Z_DONNEES(10,JO) ) * 10000  +
     &         NINT( Z_DONNEES(11,JO) ) * 100    +
     &         NINT( Z_DONNEES(12,JO) )
        IETM = NINT( Z_DONNEES(13,JO) ) * 10000  +
     &         NINT( Z_DONNEES(14,JO) ) * 100    +
     &         NINT( Z_DONNEES(15,JO) )

        IF ( Z_DONNEES(2,JO).NE.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(2,JO) )
     
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          ILPREND = 0
          DO JSAT=1,MNBSATSEL(N_AIRSBT)
            IF ( IINDIC.EQ.MNOSATSEL(N_AIRSBT,JSAT) ) ILPREND = 1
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
          ILENVE = 0
          DO JNST=1,INUMST
            IF ( IINDIC.EQ.INOSAT(JNST) ) ILENVE = JNST
          ENDDO
          IF ( ILENVE.EQ.0 ) THEN
            INUMST = INUMST + 1
            ILENVE = INUMST
            INOSAT(INUMST) = IINDIC
          ENDIF
        ELSE
          CYCLE BOUCLE_MESSAGE
        ENDIF

        IF ( Z_DONNEES(8,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(8,JO)+REPSILON)


!  informations auxiliaires

! info 1  POB etendue de la couche nuageuse
!         PRL numero de l'orbite
!         VAR numero de la ligne de balayage
!         FLG numero du paquet principal

        IVNM(1) = NVNUMB(59)
        IF ( Z_DONNEES(1375,JO).NE.RABSI ) ZPOB(1) = Z_DONNEES(1375,JO)  
        IF ( Z_DONNEES(  18,JO).NE.RABSI ) ZPRL(1) = Z_DONNEES(  18,JO)  
        IF ( Z_DONNEES(  19,JO).NE.RABSI ) ZVAR(1) = Z_DONNEES(  19,JO)
        IF ( Z_DONNEES(  20,JO).NE.RABSI )
     &    IFLG(1) = NINT( Z_DONNEES(20,JO) )

! info 2  POB hauteur de la station
!         PRL distance zenithale solaire
!         VAR azimut du soleil
!         FLG instrument satellitaire (pour le sondeur AIRS)

        IVNM(2) = NVNUMB(59)
        IF ( Z_DONNEES(21,JO).NE.RABSI ) ZPOB(2) = Z_DONNEES(21,JO)
        IF ( Z_DONNEES(22,JO).NE.RABSI ) ZPRL(2) = Z_DONNEES(22,JO)
        IF ( Z_DONNEES(23,JO).NE.RABSI ) ZVAR(2) = Z_DONNEES(23,JO)
        IF ( Z_DONNEES(42,JO).NE.RABSI ) 
     &    IFLG(2) = NINT( Z_DONNEES(42,JO) )

! info 3  specifique au sondeur AIRS

!         POB distance zenithale du satellite
!         PRL direction ou azimuth
!         VAR numero ou champ de vision
!         FLG nombre de replication de la temperature

        IVNM(3) = NVNUMB(59)
        IF ( Z_DONNEES(43,JO).NE.RABSI ) ZPOB(3) = Z_DONNEES(43,JO)
        IF ( Z_DONNEES(44,JO).NE.RABSI ) ZPRL(3) = Z_DONNEES(44,JO)
        IF ( Z_DONNEES(45,JO).NE.RABSI ) ZVAR(3) = Z_DONNEES(45,JO)
        IF ( Z_DONNEES(46,JO).NE.RABSI ) 
     &    IFLG(3) = NINT( Z_DONNEES(46,JO) )

        INBP = 3

!  Saisie des wagons

!  sondeur AIRS
!  ------------

!  composition du code qualite (IFLG) :

!     bit     1     missing value
!     bit     2     good calibration
!     bit     3     the instrument was not in science mode
!     bit     4     high noise in channel
!     bit     5     bad telemetry
!     bit     6     pop detected in channel
!     bit     7     bad gain for channel
!     bit     8     bad offset for channel
!     bit     9     undesirable channel
!     bits 20 a 23  type sondeur ( 11 pour AIRS )

        IF ( L_AIRSBT_AIRS ) THEN
          I_NB_AIRS = NINT( Z_DONNEES(46,JO) )
          BOUCLE_TB_AIRS: DO JTB=1,I_NB_AIRS
            ID = 46 + (JTB-1)*4
            IF ( Z_DONNEES(ID+4,JO).NE.RABSI ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(50)
              ZPOB(INBP) = Z_DONNEES(ID+1,JO)
              ZPRL(INBP) = Z_DONNEES(ID+2,JO)
              ZVAR(INBP) = Z_DONNEES(ID+4,JO)
              ICQPA      = 3
              IFLG(INBP) = 0
              ICQFL      = NINT(Z_DONNEES(ID+3,JO))
              I_MISS     = KBITLU(ICQFL,23,1)
              IF ( ICQFL.EQ.0 ) THEN
                IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,2)
              ELSE IF ( I_MISS.EQ.1 ) THEN
                IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,1)
              ELSE
                DO JBPCQ=16,22
                  ICQAIRS    = KBITLU(ICQFL,JBPCQ,1)
                  IFLG(INBP) = KBITEC(IFLG(INBP),JBPCQ-13,ICQAIRS)
                ENDDO
                IFLG(INBP) = KBITEC(IFLG(INBP),11,20)
              ENDIF
             ENDIF
          ENDDO BOUCLE_TB_AIRS
        ENDIF

!  sondeur AMSU-A
!  --------------

!  composition du code qualite (IFLG) :

!     bit     1     missing value
!     bit     2     good calibration
!     bit     3     no good blackbody counts for scan line
!     bit     4     no good space view counts for this line
!     bit     5     no good PRTs for this line
!     bit     6     some bad blackbody counts for scan line
!     bit     7     some bad space view counts for this line
!     bit     8     some bad PRT temps on this line
!     bit     9     coordonnee verticale : numero de canal
!     bit    10     blackbody counts could not be smoothed
!     bit    11     spaceview counts could not be smoothed
!     bit    12     scanline was calibrated, but the moon was in the space view
!     bit    13     the channel was calibrated but there was a space view scan position error
!     bit    14     the channel was calibrated but there was a blackbody scan position error
!     bit    15     the scanline was calibrated, but there was a data gap
!     bit    16     some channels were not calibrated
!     bit    17     excessive NeDT Estimate
!     bit    18     most recent calibration coefficients were used
!     bit    19     the instrument was not in science mode
!     bit    19     the instrument was not in science mode
!     bits 20 a 23  type sondeur ( 3 pour AMSU-A et 4 pour HSB )

        IF ( L_AIRSBT_AMSUA ) THEN
          BOUCLE_TB_AMSUA: DO JTB=1,15
            ID = 1387 + (JTB-1)*4
            IF ( Z_DONNEES(ID+4,JO).NE.RABSI ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(50)
              ZPOB(INBP) = Z_DONNEES(ID+1,JO)
              ZPRL(INBP) = Z_DONNEES(ID+2,JO)
              ZVAR(INBP) = Z_DONNEES(ID+4,JO)
              IFLG(INBP) = 0
              ICQFL      = NINT(Z_DONNEES(ID+3,JO))
              I_MISS     = KBITLU(ICQFL,23,1)
              IF ( ICQFL.EQ.0 ) THEN
                IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,2)
              ELSE IF ( I_MISS.EQ.1 ) THEN
                IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,1)
              ELSE
                DO JBPCQ=1,16
                  ICQAIRS    = KBITLU(ICQFL,JBPCQ,1)
                  IFLG(INBP) = KBITEC(IFLG(INBP),JBPCQ+2,ICQAIRS)
                ENDDO
                IFLG(INBP) = KBITEC(IFLG(INBP),3,20)
              ENDIF
            ENDIF
          ENDDO BOUCLE_TB_AMSUA
        ENDIF

!  sondeur HSB
!  -----------

!  composition du code qualite (IFLG) : idem sondeur AMSU-A

        IF ( L_AIRSBT_HSB ) THEN
          BOUCLE_TB_HSB: DO JTB=1,4
            ID = 46 + (JTB-1)*4
            IF ( Z_DONNEES(ID+4,JO).NE.RABSI ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(50)
              ZPOB(INBP) = Z_DONNEES(ID+1,JO)
              ZPRL(INBP) = Z_DONNEES(ID+2,JO)
              ZVAR(INBP) = Z_DONNEES(ID+4,JO)
              IFLG(INBP) = 0
              ICQFL      = NINT(Z_DONNEES(ID+3,JO))
              I_MISS     = KBITLU(ICQFL,23,1)
              IF ( ICQFL.EQ.0 ) THEN
                IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,2)
              ELSE IF ( I_MISS.EQ.1 ) THEN
                IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,1)
              ELSE
                DO JBPCQ=1,16
                  ICQAIRS    = KBITLU(ICQFL,JBPCQ,1)
                  IFLG(INBP) = KBITEC(IFLG(INBP),JBPCQ+2,ICQAIRS)
                ENDDO
                IFLG(INBP) = KBITEC(IFLG(INBP),4,20)
              ENDIF
            ENDIF
          ENDDO BOUCLE_TB_HSB
        ENDIF

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.3 ) THEN
          INBRETOT       = INBRETOT + 1
          INBSAT(ILENVE) = INBSAT(ILENVE) + 1
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO BOUCLE_MESSAGE

!-----------------------------------------------------------------------

      WRITE (NULOUT,301) INBEXTOT,INBRETOT
      DO JNST=1,INUMST
        WRITE (NULOUT,302) INOSAT(JNST),INBSAT(JNST)
      ENDDO
      WRITE (NULOUT,303)
      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,304) CLSATOUT,CLNBSATOUT

 301  FORMAT(/,'     Extraction des donnees AIRSBT ',/,5X,30('-'),//,
     &  ' Nombre messages extraits   : ',I6,/,' Nombre messages ',
     &  'retenus    : ',I6,/)
 302  FORMAT(' Satellite :  ',I3,6X,I6,' messages')
 303  FORMAT(/)
 304  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))

      RETURN
      END
