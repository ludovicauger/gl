      SUBROUTINE EXT_QUIKSCAT(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     &                        PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"


      PARAMETER ( JP_NBX_PAR = 30      , JP_DIM_STRUCT = 124          )

      CHARACTER  CLLAT            * 12 , CLLON                     * 12
      CHARACTER  CDTYPM           * 10 , CL_NULL                 *    5

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER CLINDIC*12,CLSATOUT(10)*3,CLNBSATOUT(10)*6
      INTEGER   INCQ(0:3),INOSAT(30),INBSAT(30),INBSATOUT(10)

      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

#include "oulan_yombitu.h"

      CL_NULL  = 'NULL'//CHAR(0)

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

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

      IZERO        = 0
      ICQUN        = 1

      INUMST       = 0
      INBEXTOT     = 0
      INBRETOT     = 0
      INBPRECIP    = 0

      Z_EPSILON_M  = -1.E-10
      Z_EPSILON_P  = +1.E-10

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
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

! 124 valeurs pour 1 message

      BOUCLE_MESSAGE: DO JO=1,I_NB_MESS
        IF ( LCUTOFF .AND. CL_DONNEES(1,JO)(1:14).GT.CDATFIN(4) )
     &    CYCLE BOUCLE_MESSAGE
        INBEXTOT = INBEXTOT + 1
        IF ( NINT(Z_DONNEES(30,JO)).LT.1 .OR.
     &       NINT(Z_DONNEES(30,JO)).GT.4      ) CYCLE BOUCLE_MESSAGE
        IF ( Z_DONNEES(35,JO).NE.RABSI .AND.
     &       ( Z_DONNEES(35,JO).LT.Z_EPSILON_M .OR. 
     &         Z_DONNEES(35,JO).GT.Z_EPSILON_P      ) ) THEN
          INBPRECIP = INBPRECIP + 1
          CYCLE BOUCLE_MESSAGE
        ENDIF

        IRLN     = NABSO
        IOTP     = NABSO
        IOCH     = NABSO
        ZLAT     = RABSO
        ZLON     = RABSO
        IDAT     = NABSO
        IETM     = NABSO
        ZALT     = RABSO
        INLV     = NABSO
        IRFL     = 11111
        ISTD     = 0
        CLINDIC  = '            '
        CLLAT    = '            '
        CLLON    = '            '
        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSCATT
        ZLAT = Z_DONNEES(21,JO)
        ZLON = Z_DONNEES(22,JO)
        IF ( Z_DONNEES(21,JO).EQ.RABSI .OR. Z_DONNEES(22,JO).EQ.RABSI ) 
     &    CYCLE BOUCLE_MESSAGE
        IF ( ZLAT.LT. -90. .OR. ZLAT.GT. 90. ) CYCLE BOUCLE_MESSAGE
        IF ( ZLON.LT.-180. .OR. ZLON.GT.180. ) CYCLE BOUCLE_MESSAGE

        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON

        CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,ZLAT,IOCH)

        IDAT = NINT( Z_DONNEES(15,JO) ) * 10000  +
     &         NINT( Z_DONNEES(16,JO) ) * 100    +
     &         NINT( Z_DONNEES(17,JO) )
        IETM = NINT( Z_DONNEES(18,JO) ) * 10000  +
     &         NINT( Z_DONNEES(19,JO) ) * 100    +
     &         NINT( Z_DONNEES(20,JO) )

        IF ( Z_DONNEES(2,JO).NE.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(2,JO) )
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          ILPREND = 0
          DO JSAT=1,MNBSATSEL(N_QUIKSCAT)
            IF ( IINDIC.EQ.MNOSATSEL(N_QUIKSCAT,JSAT) ) ILPREND = 1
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
            INBSAT(INUMST) = 1
          ELSE
            INBSAT(ILENVE) = INBSAT(ILENVE) + 1
          ENDIF
        ELSE
          CYCLE BOUCLE_MESSAGE
        ENDIF

        IRFL = 11111
        IF ( Z_DONNEES(10,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(10,JO)+REPSILON)

!  informations auxiliaires

! info 1  numero de ligne sur la trace
!         numero de la cellule
!         code qualite du vent

        IVNM(1) = NVNUMB(59)
        IF ( Z_DONNEES(25,JO).NE.RABSI )
     &    ZPOB(1) = Z_DONNEES(25,JO)  
        IF ( Z_DONNEES(26,JO).NE.RABSI )
     &    ZPRL(1) = Z_DONNEES(26,JO)
        IF ( Z_DONNEES(27,JO).NE.RABSI )
     &    ZVAR(1) = Z_DONNEES(27,JO)


        I_NB_VENTS = 0
        IF ( Z_DONNEES(30,JO).NE.RABSI )
     &    I_NB_VENTS = NINT(Z_DONNEES(30,JO))

        INBP  = 1
        I_FLG = 0
        ICQCV = 3
        ICQPA = 3
        I_FLG = KBITEC(I_FLG,ICQCV, 1)
        I_FLG = KBITEC(I_FLG,ICQPA, 3)

        BOUCLE_VENTS: DO JW=1,I_NB_VENTS
          IPW = 36 + (JW-1)*5
          IF ( Z_DONNEES(IPW+1,JO).NE.RABSI .AND.
     &         Z_DONNEES(IPW+3,JO).NE.RABSI        ) THEN
            ZFF  = Z_DONNEES(IPW+1,JO)
            ZDD  = Z_DONNEES(IPW+3,JO)
            ZU   = - ZFF * SIN(ZDD*RDERAD)
            ZV   = - ZFF * COS(ZDD*RDERAD)
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(62)
            ZPOB(INBP) = Z_DONNEES(IPW+2,JO)
            ZPRL(INBP) = Z_DONNEES(IPW+5,JO)
            ZVAR(INBP) = ZU
            IFLG(INBP) = I_FLG
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(61)
            ZPOB(INBP) = Z_DONNEES(IPW+4,JO)
            ZPRL(INBP) = Z_DONNEES(IPW+5,JO)
            ZVAR(INBP) = ZV
            IFLG(INBP) = I_FLG
          ENDIF
        ENDDO BOUCLE_VENTS
 
        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.1 ) THEN
          INBRETOT       = INBRETOT + 1
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + INBP
          IF ( L_GEOPOINTS ) 
     &      WRITE (NULGEO,'(F11.5,F11.5,I5)') ZLON,ZLAT,IINDIC
        ENDIF
 
      ENDDO BOUCLE_MESSAGE

!-----------------------------------------------------------------------

      WRITE (NULOUT,301) INBEXTOT,INBRETOT,INBPRECIP
      DO JNST=1,INUMST
        WRITE (NULOUT,302) INOSAT(JNST),INBSAT(JNST)
      ENDDO
      WRITE (NULOUT,303)
      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,304) CLSATOUT,CLNBSATOUT

 301  FORMAT(/,'     Extraction des donnees QUIKSCAT',/,5X,31('-'),//,
     &  ' Nombre messages extraits ',20X,': ',I6,/,' Nombre messages',
     &  ' retenus ',21X,': ',I6,/,' Nombre messages avec precipitati',
     &  'ons nulles   : ',I6,/)
 302  FORMAT(' Satellite :  ',I3,3X,I6,' messages')
 303  FORMAT(/)
 304  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))

!-----------------------------------------------------------------------

      RETURN
      END
