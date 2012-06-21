      SUBROUTINE EXT_TOVSAMSUA(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     &                         PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      PARAMETER ( JP_NBX_PAR = 20      , JP_DIM_STRUCT = 133          )

      CHARACTER  CLLAT            * 12 , CLLON                     * 12
      CHARACTER  CDTYPM           * 10 , CL_NULL                   *  5

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(JP_DIM_STRUCT,KNBMESS)
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER CLINDIC*12,CLSATOUT(10)*3,CLNBSATOUT(10)*6
      CHARACTER CLSATECH(10)*3,CLNBSATECH(10)*6
      INTEGER   INBSATOUT(10),INBSATECH(10)
      INTEGER   IORD(KNBMESS),IPROST(11),INOSTVU(11),ISCRET(56)
      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER   INCQ(0:3),ICODL(0:3),ICODC(0:18),INOSAT(30),INBSAT(30)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

#include "oulan_yombitu.h"

      CL_NULL  = 'NULL'//CHAR(0)

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICODL(0) = 0
      ICODL(1) = 1
      ICODL(2) = 0
      ICODL(3) = 0

      ICODC( 0) = 1
      ICODC( 1) = 0
      ICODC( 2) = 0
      ICODC( 3) = 1
      ICODC( 4) = 0
      ICODC( 5) = 0
      ICODC( 6) = 0
      ICODC( 7) = 1
      ICODC( 8) = 0
      ICODC( 9) = 0
      ICODC(10) = 0
      ICODC(11) = 1
      ICODC(12) = 0
      ICODC(13) = 0
      ICODC(14) = 0
      ICODC(15) = 1
      ICODC(16) = 0
      ICODC(17) = 0
      ICODC(18) = 0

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

      DO J=1,11
        IPROST(J)  = 0
        INOSTVU(J) = 0
      ENDDO

      DO J=1,56
        ISCRET(J) = 0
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

      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE

      DO J2=1,KNBMESS
        DO J1=1,5
          CL_DONNEES(J1,J2) = '                              '//
     &    '                                                     '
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
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

! 133 valeurs pour 1 message

      IF ( MNBSATSEL(N_TOVSAMSUA).GT.5 ) THEN
      ELSE
        DO JSAT=1,MNBSATSEL(N_TOVSAMSUA)
          MNOSATSEL(N_TOVSAMSUA,MNBSATSEL(N_TOVSAMSUA)+JSAT) = 
     &      MNOSATSEL(N_TOVSAMSUA,JSAT) + 100
        ENDDO
        MNBSATSEL(N_TOVSAMSUA) = MNBSATSEL(N_TOVSAMSUA) * 2
      ENDIF
      BOUCLE_LANNION: DO JO=1,I_NB_MESS
        IF ( Z_DONNEES(2,JO).EQ.211 ) 
     &    Z_DONNEES(12,JO) = Z_DONNEES(12,JO) + 100.
      ENDDO BOUCLE_LANNION
        
      IF ( LAMSUAECH ) THEN
        I_NB_SAT_ECH = 0
        INBSATECH    = 0
        BOUCLE_ECH1: DO JO=1,I_NB_MESS
          IF ( Z_DONNEES(12,JO).NE.RABSI ) THEN
            IINDIC = NINT( Z_DONNEES(12,JO) )
            WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
            ILPREND = 0
            DO JSAT=1,MNBSATSEL(N_TOVSAMSUA)
              IF ( IINDIC.EQ.MNOSATSEL(N_TOVSAMSUA,JSAT) ) ILPREND = 1
            ENDDO
            IF ( ILPREND.EQ.1 ) THEN
              ILYEST = 0
              DO JSAT=1,I_NB_SAT_ECH
                IF ( CLINDIC(8:10).EQ.CLSATECH(JSAT) ) ILYEST = JSAT
              ENDDO
              IF ( ILYEST.EQ.0 ) THEN
                I_NB_SAT_ECH = I_NB_SAT_ECH + 1
                IF ( I_NB_SAT_ECH.LE.10 ) THEN
                  CLSATECH(I_NB_SAT_ECH)  = CLINDIC(8:10)
                  INBSATECH(I_NB_SAT_ECH) = 1
                ENDIF
              ELSE IF ( ILYEST.LE.10 ) THEN
                INBSATECH(ILYEST) = INBSATECH(ILYEST) + 1
              ENDIF
            ENDIF
          ENDIF
        ENDDO BOUCLE_ECH1

        IPROST(1) = 0
        BOUCLE_ECH2: DO JST=2,I_NB_SAT_ECH+1
          IPROST(JST) = IPROST(JST-1) + INBSATECH(JST-1)
        ENDDO BOUCLE_ECH2

        BOUCLE_ECH3: DO JO=1,I_NB_MESS
          IF ( Z_DONNEES(12,JO).NE.RABSI ) THEN
            IINDIC = NINT( Z_DONNEES(12,JO) )
            WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
            ILYEST = 0
            DO JSAT=1,I_NB_SAT_ECH
              IF ( CLINDIC(8:10).EQ.CLSATECH(JSAT) ) ILYEST = JSAT
            ENDDO
            IF ( ILYEST.EQ.0 ) THEN
              INOSTVU(I_NB_SAT_ECH+1) = INOSTVU(I_NB_SAT_ECH+1) + 1
              IORD(IPROST(I_NB_SAT_ECH+1)+INOSTVU(I_NB_SAT_ECH+1)) = JO
            ELSE
              INOSTVU(ILYEST) = INOSTVU(ILYEST) + 1
              IORD(IPROST(ILYEST)+INOSTVU(ILYEST)) = JO
            ENDIF
          ELSE
            INOSTVU(I_NB_SAT_ECH+1) = INOSTVU(I_NB_SAT_ECH+1) + 1
            IORD(IPROST(I_NB_SAT_ECH+1)+INOSTVU(I_NB_SAT_ECH+1)) = JO
          ENDIF
        ENDDO BOUCLE_ECH3

        DO JSC=1,56
          INOSC = MOD( JSC , NAMSUASAUT+1 )
          IF ( INOSC.EQ.1 ) ISCRET(JSC) = 1
        ENDDO
      ENDIF

      I_NB_LANNION   = 0
      I_NB_BRACK     = 0
      I_NB_CEP       = 0
      I_NB_AUTRE     = 0
      I_NB_LANNION_P = 0
      I_NB_BRACK_P   = 0
      I_NB_CEP_P     = 0
      I_NB_AUTRE_P   = 0
      BOUCLE_MESSAGE: DO JOD=1,I_NB_MESS
        JO = JOD
        IF ( LAMSUAECH ) JO = IORD(JOD)
        IF ( LCUTOFF .AND. 
     &       CL_DONNEES(1,JO)(1:14).GT.CDATFIN(4) ) CYCLE BOUCLE_MESSAGE
        INBEXTOT = INBEXTOT + 1
        ILSAUTE  = 0
        IF ( NINT(Z_DONNEES(2,JO)).EQ.211 ) THEN
          I_NB_LANNION = I_NB_LANNION + 1
        ELSE IF ( NINT(Z_DONNEES(2,JO)).EQ.74 ) THEN
          I_NB_BRACK   = I_NB_BRACK + 1
        ELSE IF ( NINT(Z_DONNEES(2,JO)).EQ.98 ) THEN
          I_NB_CEP     = I_NB_CEP + 1
        ELSE
          I_NB_AUTRE   = I_NB_AUTRE + 1
        ENDIF

!  Selection en fonction du producteur

      IF (  ( NINT(Z_DONNEES(2,JO)).EQ.211 .AND. .NOT.L_TAMSUA_LANNION ) 
     & .OR. ( NINT(Z_DONNEES(2,JO)).EQ.74  .AND. .NOT.L_TAMSUA_BRACK   )
     & .OR. ( NINT(Z_DONNEES(2,JO)).EQ.98  .AND. .NOT.L_TAMSUA_CEP     )
     &   ) CYCLE BOUCLE_MESSAGE

        IF ( LAMSUAECH ) THEN
          I_NB_MES_PAQ = NINT(Z_DONNEES(133,JO))
          INOL    = (JOD-1) / I_NB_MES_PAQ
          INOL    = MOD( INOL+1 , NAMSUASAUT+1 )
          INOSCAN = NINT( Z_DONNEES(17,JO) )
          INOC    = 0
          IF ( INOSCAN.GE.1 .AND. INOSCAN.LE.30 ) INOC = ISCRET(INOSCAN)
          IF ( INOL*INOC.NE.1 ) ILSAUTE = 1
        ENDIF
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

        IOTP = NSATEM
        ZLAT = Z_DONNEES(27,JO)
        ZLON = Z_DONNEES(28,JO)
        IF ( I_CQ_BDM(27,JO).EQ.2 .OR. Z_DONNEES(27,JO).EQ.RABSI .OR.
     &       I_CQ_BDM(28,JO).EQ.2 .OR. Z_DONNEES(28,JO).EQ.RABSI      ) 
     &    CYCLE BOUCLE_MESSAGE
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        ICODPRO = NINT(Z_DONNEES(2,JO))
        IF ( ICODPRO.NE.74 .AND. ICODPRO.NE.98 .AND.
     &       ICODPRO.NE.211 ) ICODPRO = 0

        CALL OULAN_CAROBS(IOTP,CDTYPM,ICODPRO,IZERO,IZERO,IZERO,
     &                    IZERO,IZERO,IZERO,ZLAT,IOCH)

        IDAT = NINT( Z_DONNEES(21,JO) ) * 10000  +
     &         NINT( Z_DONNEES(22,JO) ) * 100    +
     &         NINT( Z_DONNEES(23,JO) )
        IETM = NINT( Z_DONNEES(24,JO) ) * 10000  +
     &         NINT( Z_DONNEES(25,JO) ) * 100    +
     &         NINT( Z_DONNEES(26,JO) )

        IF ( Z_DONNEES(12,JO).NE.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(12,JO) )
     
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          ILPREND = 0
          DO JSAT=1,MNBSATSEL(N_TOVSAMSUA)
            IF ( IINDIC.EQ.MNOSATSEL(N_TOVSAMSUA,JSAT) ) ILPREND = 1
          ENDDO
          IF ( ILPREND.EQ.0 .OR. ILSAUTE.EQ.1 ) THEN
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

        IF ( I_CQ_BDM(27,JO).NE.NABSI )
     &    ICQLAT = INCQ(I_CQ_BDM(27,JO))
        IF ( I_CQ_BDM(28,JO).NE.NABSI )
     &    ICQLON = INCQ(I_CQ_BDM(28,JO))
        IF ( I_CQ_BDM(21,JO).NE.NABSI .AND.
     &       I_CQ_BDM(22,JO).NE.NABSI .AND.
     &       I_CQ_BDM(23,JO).NE.NABSI )
     &    ICQDAT = MAX0( INCQ(I_CQ_BDM(21,JO)) ,
     &                   MAX0( INCQ(I_CQ_BDM(22,JO)) ,
     &                         INCQ(I_CQ_BDM(23,JO)) ) )
        IF ( I_CQ_BDM(24,JO).NE.NABSI .AND.
     &       I_CQ_BDM(25,JO).NE.NABSI .AND.
     &       I_CQ_BDM(26,JO).NE.NABSI )
     &    ICQETM = MAX0( INCQ(I_CQ_BDM(24,JO)) ,
     &                   MAX0( INCQ(I_CQ_BDM(25,JO)) ,
     &                         INCQ(I_CQ_BDM(26,JO)) ) )
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT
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
        BOUCLE_TB: DO JTB=1,15
          IF ( .NOT.LTAMSUATB(JTB) ) CYCLE BOUCLE_TB
          ID = 42 + (JTB-1)*6
          IF ( Z_DONNEES(ID+6,JO).NE.RABSI ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(50)
!           ZPOB(INBP) = Z_DONNEES(ID+1,JO)
            ZPOB(INBP) = FLOAT(JTB)
            ZPRL(INBP) = RABSO
            ZVAR(INBP) = Z_DONNEES(ID+6,JO)
            ICQPA      = 3
            IF ( I_CQ_BDM(ID+6,JO).NE.NABSI )
     &        ICQPA = I_CQ_BDM(ID+6,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,16)
          ENDIF
        ENDDO BOUCLE_TB
        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.3 ) THEN
          IF ( NINT(Z_DONNEES(2,JO)).EQ.211 ) THEN
            I_NB_LANNION_P = I_NB_LANNION_P + 1
          ELSE IF ( NINT(Z_DONNEES(2,JO)).EQ.74 ) THEN
            I_NB_BRACK_P   = I_NB_BRACK_P + 1
          ELSE IF ( NINT(Z_DONNEES(2,JO)).EQ.98 ) THEN
            I_NB_CEP_P     = I_NB_CEP_P + 1
          ELSE
            I_NB_AUTRE_P   = I_NB_AUTRE_P + 1
          ENDIF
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
      WRITE (NULOUT,305) I_NB_LANNION,I_NB_LANNION_P,I_NB_BRACK,
     &  I_NB_BRACK_P,I_NB_CEP,I_NB_CEP_P,I_NB_AUTRE,I_NB_AUTRE_P
      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,304) CLSATOUT,CLNBSATOUT

 301  FORMAT(/,'     Extraction des donnees TOVSAMSUA',/,5X,32('-'),//,
     &  ' Nombre messages extraits   : ',I6,/,' Nombre messages rete',
     &  'nus    : ',I6,/)
 302  FORMAT(' Satellite :  ',I3,6X,I6,' messages')
 303  FORMAT(/)
 304  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))
 305  FORMAT(/,'   producteur      nombre de messages extraits     no',
     & 'mbre de messsages retenus',//,5X,'Lannion',18X,I6,26X,I6,/,5X,
     & 'Bracknell',16X,I6,26X,I6,/,5X,'CEP',22X,I6,26X,I6,/,5X,'autre',
     & 20X,I6,26X,I6,/)

      RETURN
      END
