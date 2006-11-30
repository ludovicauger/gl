      SUBROUTINE EXT_TOVSHIRS_ECH(
     &   CD_CODPRO,KNBMESS,KNBMECR,CDTYPM,KNBWAG,PLATN,PLATS,PLONO,
     &   PLONE,K_NB_BOITES,K_NB_BDL,P_LLBOX,K_NO_BBDL,KPLEIN)
!-----------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      PARAMETER ( JP_NBX_PAR = 25      , JP_DIM_STRUCT = 170          )

      CHARACTER  CLLAT            * 12 , CLLON                   *   12
      CHARACTER  CDTYPM           * 10 , CD_CODPRO               *    3
      CHARACTER  CL_NULL          *  5

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS            *   20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE             *   14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)       *   15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)   *   80
      CHARACTER  CL_FROM          *  1 , CL_ORDER                *    1
      CHARACTER  CL_BASE          *  1 , CL_WHERE                * 1023
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      INTEGER    K_NO_BBDL(K_NB_BDL,2)
      REAL       P_LLBOX(K_NB_BOITES,4)

      CHARACTER  CLINDIC*12,CLSATOUT(10)*3,CLNBSATOUT(10)*6
      CHARACTER  CLPROD*9,CLSOUL*9
      INTEGER    ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER    INBSATOUT(10)
      INTEGER    I_NOS_EX(MNBSATSEL(N_TOVSHIRS))
      INTEGER    I_NBM_EX(MNBSATSEL(N_TOVSHIRS))
      INTEGER    I_NBM_OK(MNBSATSEL(N_TOVSHIRS))
      INTEGER    I_NBM_SE(MNBSATSEL(N_TOVSHIRS))
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

      INTEGER,   ALLOCATABLE :: IL_Y_EST  (:,:)
      REAL,      ALLOCATABLE :: Z_INFO    (:,:)

#include "oulan_yombitu.h"

      CL_NULL  = 'NULL'//CHAR(0)

      IZERO         = 0
      ICQUN         = 1

      INUMST        = 0
      INBRETOT      = 0
      I_NBM_EX      = 0
      I_NBM_OK      = 0
      I_NBM_SE      = 0
      I_NOS_EX      = 0

      CLNBSATOUT    = '      '
      CLSATOUT      = '   '
      INBSATOUT     = 0

      I_NB_SAT      = 0
      I_NB_SAT_OUT  = 0

      IF ( CD_CODPRO.EQ.'211' ) THEN
        CLPROD = 'Lannion  '
        CLSOUL = '-------  '
      ELSE IF ( CD_CODPRO.EQ.' 74' ) THEN
        CLPROD = 'Bracknell'
        CLSOUL = '---------'
      ELSE IF ( CD_CODPRO.EQ.' 98' ) THEN
        CLPROD = 'CEPMMT   '
        CLSOUL = '------   '
      ELSE IF ( CD_CODPRO.EQ.'254' ) THEN
        CLPROD = 'EUMETSAT '
        CLSOUL = '-------- '
      ENDIF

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

      CL_WHERE( 1:24) = ' AND PROD_ORI = '//CD_CODPRO//' AND '
      CL_WHERE(25:41) = 'LLTBUFR_VAL IN ('''
      ID = 41
      DO J=1,MNBSATSEL(N_TOVSHIRS)
        WRITE (CL_WHERE(ID+1:ID+3),'(I3)') MNOSATSEL(N_TOVSHIRS,J)
        IF ( J.LT.MNBSATSEL(N_TOVSHIRS) ) THEN
          CL_WHERE(ID+4:ID+6) = ''','''
          ID = ID + 6
        ELSE
          CL_WHERE(ID+4:ID+5) = ''')'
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

      KNBMECR = 0
      KPLEIN  = 0

      ALLOCATE ( IL_Y_EST  ( K_NB_BOITES , MNBSATSEL(N_TOVSHIRS)     ) )
      ALLOCATE ( Z_INFO    ( K_NB_BOITES , MNBSATSEL(N_TOVSHIRS) * 2 ) )
      IL_Y_EST = 0
      Z_INFO   = -1.

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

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

!  Selection des messages suivant echantillonage retenu
!  ----------------------------------------------------

      BOUCLE_SEL_MESS: DO JO=1,I_NB_MESS

!  selection en fonction du satellite et comptages
!  -----------------------------------------------

        IF ( Z_DONNEES(12,JO).NE.RABSI ) THEN
          IINDIC  = NINT( Z_DONNEES(12,JO) )
          I_MYSAT = 0
          DO JSAT=1,MNBSATSEL(N_TOVSHIRS)
            IF ( IINDIC.EQ.MNOSATSEL(N_TOVSHIRS,JSAT) ) I_MYSAT = JSAT
          ENDDO
          IF ( I_MYSAT.EQ.0 ) THEN
            ILYEST  = 0
            CLINDIC = '            '
            WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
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
            CYCLE BOUCLE_SEL_MESS
          ENDIF
          I_MYSAT = 0
          DO JNST=1,INUMST
            IF ( IINDIC.EQ.I_NOS_EX(JNST) ) I_MYSAT = JNST
          ENDDO
          IF ( I_MYSAT.EQ.0 ) THEN
            INUMST  = INUMST + 1
            I_MYSAT = INUMST
            I_NOS_EX(INUMST) = IINDIC
          ENDIF
          I_NBM_EX(I_MYSAT) = I_NBM_EX(I_MYSAT) + 1
        ELSE
          CYCLE BOUCLE_SEL_MESS
        ENDIF

!  selection en fonction des coordonnees geographiques
!  ---------------------------------------------------

        IF ( Z_DONNEES(27,JO).EQ.RABSI.OR.Z_DONNEES(28,JO).EQ.RABSI )
     &    CYCLE BOUCLE_SEL_MESS

        LSEARCH = .TRUE.
        I_MYBOX = -1

        I_NO_BANDE = INT( (Z_DONNEES(27,JO)+89.99999999)/1.125 ) + 1
        JBOX       = K_NO_BBDL(I_NO_BANDE,1)
        JBOX_MAX   = K_NO_BBDL(I_NO_BANDE,1) + K_NO_BBDL(I_NO_BANDE,2)
        DO WHILE ( LSEARCH )
          IF ( Z_DONNEES(27,JO).GT.P_LLBOX(JBOX,1) .AND.
     &         Z_DONNEES(27,JO).LE.P_LLBOX(JBOX,2) .AND.
     &         Z_DONNEES(28,JO).GT.P_LLBOX(JBOX,3) .AND.
     &         Z_DONNEES(28,JO).LE.P_LLBOX(JBOX,4)       ) THEN
            I_MYBOX = JBOX
            LSEARCH = .FALSE.
          ELSE
            JBOX = JBOX + 1
            IF ( JBOX.GE.JBOX_MAX ) LSEARCH = .FALSE.
          ENDIF
          IF ( JBOX.GT.K_NB_BOITES ) LSEARCH = .FALSE.
        ENDDO
        IF ( I_MYBOX.LE.0 ) CYCLE BOUCLE_SEL_MESS

!  selection en fonction de l'heure d'insertion dans la BDM, si necessaire
!  -----------------------------------------------------------------------

        IF ( LCUTOFF .AND. CL_DONNEES(1,JO)(1:14).GT.CDATFIN(4) )
     &    CYCLE BOUCLE_SEL_MESS

!  selection en fonction de la temperature de brillance du canal 8
!  ---------------------------------------------------------------

        I_TB = (I_MYSAT-1)*2 + 1
        IF (Z_DONNEES(90,JO).GT.0..AND.Z_DONNEES(90,JO).LT.1000.) THEN 
          I_NBM_OK(I_MYSAT)            = I_NBM_OK(I_MYSAT) + 1
          IF ( Z_DONNEES(90,JO).GT.Z_INFO(I_MYBOX,I_TB) ) THEN
            Z_INFO(I_MYBOX,I_TB  )     = Z_DONNEES(90,JO)
            Z_INFO(I_MYBOX,I_TB+1)     = I_MYSAT
            IL_Y_EST(I_MYBOX,I_MYSAT)  = JO
          ENDIF
        ELSE
          CYCLE BOUCLE_SEL_MESS
        ENDIF

      ENDDO BOUCLE_SEL_MESS

      I_NB_SAT = INUMST

!-----------------------------------------------------------------------

!  Traitements
!  -----------

! 170 valeurs pour 1 message

      BOUCLE_SATELLITES: DO JNOS=1,I_NB_SAT
      BOUCLE_BOITES: DO JNOB=1,K_NB_BOITES
        IF ( IL_Y_EST(JNOB,JNOS).EQ.0 ) CYCLE BOUCLE_BOITES
        I_NBM_SE(JNOS) = I_NBM_SE(JNOS) + 1
        JO       = IL_Y_EST(JNOB,JNOS)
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
        CLINDIC  = " '        ' "
        CLLAT    = '            '
        CLLON    = '            '
        ICQLAT   = 1
        ICQLON   = 1
        ICQDAT   = 1
        ICQETM   = 1
        ICQALT   = 1

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSATEM
        ZLAT = Z_DONNEES(27,JO)
        ZLON = Z_DONNEES(28,JO)
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        ICODPRO = NINT(Z_DONNEES(2,JO))
        IF ( ICODPRO.NE. 74 .AND. ICODPRO.NE. 98 .AND.
     &       ICODPRO.NE.211 .AND. ICODPRO.NE.254       ) ICODPRO = 0

        CALL OULAN_CAROBS(IOTP,CDTYPM,ICODPRO,IZERO,IZERO,ZLAT,IOCH)

        IDAT = NINT( Z_DONNEES(21,JO) ) * 10000  +
     &         NINT( Z_DONNEES(22,JO) ) * 100    +
     &         NINT( Z_DONNEES(23,JO) )
        IETM = NINT( Z_DONNEES(24,JO) ) * 10000  +
     &         NINT( Z_DONNEES(25,JO) ) * 100    +
     &         FLOOR( Z_DONNEES(26,JO) )

        IINDIC = NINT( Z_DONNEES(12,JO) )
        WRITE (CLINDIC(8:10),'(I3.3)') IINDIC

        IF ( Z_DONNEES(10,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(10,JO)+REPSILON)

!  informations auxiliaires

! info 1  NCMSSIA, NCMSCLA, NCMFOVA

        IVNM(1) = NVNUMB(59)
        IF ( Z_DONNEES(13,JO).NE.RABSI ) 
     &    ZPOB(1) = Z_DONNEES(13,JO)  
        IF ( Z_DONNEES(16,JO).NE.RABSI )
     &    ZPRL(1) = Z_DONNEES(16,JO)
        IF ( Z_DONNEES(17,JO).NE.RABSI )
     &    ZVAR(1) = Z_DONNEES(17,JO)

! info 2  NCMSTHA, NCMSAZA, NCMSABA

        IVNM(2) = NVNUMB(59)
        IF ( Z_DONNEES(29,JO).NE.RABSI )
     &    ZPOB(2) = Z_DONNEES(29,JO)
        IF ( Z_DONNEES(30,JO).NE.RABSI )
     &    ZPRL(2) = Z_DONNEES(30,JO)
        IF ( Z_DONNEES(31,JO).NE.RABSI )
     &    ZVAR(2) = Z_DONNEES(31,JO)

! info 3  NCMSOZA, NCMSOBA

        IVNM(3) = NVNUMB(59)
        IF ( Z_DONNEES(32,JO).NE.RABSI )
     &    ZPOB(3) = Z_DONNEES(32,JO)
        IF ( Z_DONNEES(33,JO).NE.RABSI )
     &    ZPRL(3) = Z_DONNEES(33,JO)

        INBP = 3

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    16     coordonnee verticale : numero de canal

        ICQCV = 3
        ICQPA = 3
        DO JTB=1,19
          IF ( .NOT.LTHIRSTB(JTB) ) CYCLE
          ID = 42 + (JTB-1)*6
          IF ( Z_DONNEES(ID+6,JO).NE.RABSI ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(50)
            ZPOB(INBP) = Z_DONNEES(ID+1,JO)
            ZPRL(INBP) = RABSO
            ZVAR(INBP) = Z_DONNEES(ID+6,JO)
            ICQPA      = 3
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,16)
          ENDIF
        ENDDO
        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.3 ) THEN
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

      ENDDO BOUCLE_BOITES
      ENDDO BOUCLE_SATELLITES

!-----------------------------------------------------------------------

      WRITE (NULOUT,201) CLPROD,CLSOUL,I_NB_MESS,INBRETOT
      DO JNST=1,I_NB_SAT
        WRITE (NULOUT,202) I_NOS_EX(JNST),I_NBM_EX(JNST),
     &                     I_NBM_OK(JNST),I_NBM_SE(JNST)
      ENDDO
      WRITE (NULOUT,203)
      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,204) CLSATOUT,CLNBSATOUT

 201  FORMAT(/,'     Extraction des donnees TOVSHIRS ',A9,/,5X,32('-'),
     &  A9,//,' Nombre messages extraits   : ',I6,/,' Nombre messages',
     &  ' retenus    : ',I6,//,22X,'extraits     testes    retenus',/)
 202  FORMAT(' Satellite :  ',I3,6X,I6,5X,I6,5X,I6)
 203  FORMAT(/)
 204  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))

!-----------------------------------------------------------------------

      DEALLOCATE ( IL_Y_EST )
      DEALLOCATE ( Z_INFO   )

      RETURN
      END
