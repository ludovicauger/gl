      SUBROUTINE EXT_SYNOR(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
C

#include "pardimo_oulan.h"
#include "yomlwp_oulan.h"
#include "yompin_oulan.h"
#include "yomddrp_oulan.h"
#include "yomtomv_oulan.h"
#include "yomdirs_oulan.h"
#include "yomnbob_oulan.h"
#include "yomdate_oulan.h"
#include "yomcsts_oulan.h"
C
      PARAMETER ( JP_NBX_PAR = 10       )
C
      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10
C
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(100,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(100,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

#include "yomfthermo_oulan.h"
#include "yombitu_oulan.h"
C
      EW(T) = EXP( 60.22274788372                                    -
     S             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -
     S             ( 6822.400210096 -
     S               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -
     S             ALOG(T)*( 5.139266694451 -
     S               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )
C
      KNBMECR = 0
      KPLEIN  = 0
C
      ZALTSY  = 500.
C
      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
      ICQUN   = 1
C
C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(1)
      CL_MAX_DATE         = CDATFIN(1)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT  = PLATS
      DL_MAX_LAT  = PLATN
      DL_MIN_LON  = PLONO
      DL_MAX_LON  = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
         DO J1=1,100
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
         DO 202 JO=1,I_NB_MESS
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
C
            DO 201 JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
 201        CONTINUE
C
C  Saisie de la locomotive
C
         IOTP = NSYNOP
         ZLAT = Z_DONNEES(14,JO)
         ZLON = Z_DONNEES(15,JO)
         IF ( I_CQ_BDM(14,JO).EQ.2 .OR. I_CQ_BDM(15,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         ITYPSTA = 3
         IZERO   = 0
         IF (Z_DONNEES(8,JO).NE.RABSI) ITYPSTA = NINT(Z_DONNEES(8,JO))
         CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPSTA,IZERO,IZERO,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES( 9,JO) ) * 10000  +
     S          NINT( Z_DONNEES(10,JO) ) * 100    +
     S          NINT( Z_DONNEES(11,JO) )
         IETM = NINT( Z_DONNEES(12,JO) ) * 10000  +
     S          NINT( Z_DONNEES(13,JO) ) * 100
         IINDIC = NINT(Z_DONNEES(1,JO))*1000000 + NINT(Z_DONNEES(2,JO))
         WRITE (CLINDIC(3:10),'(I8.8)') IINDIC
         IF ( Z_DONNEES(16,JO).NE.RABSI ) ZALT = Z_DONNEES(16,JO)
C
         IF ( I_CQ_BDM(14,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(14,JO))
         IF ( I_CQ_BDM(15,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(15,JO))
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(16,JO))
         IF ( I_CQ_BDM( 9,JO).NE.NABSI .AND. I_CQ_BDM(10,JO).NE.NABSI
     S        .AND. I_CQ_BDM(11,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(9,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM(10,JO)) ,
     S                           INCQ(I_CQ_BDM(11,JO)) ) )
         IF ( I_CQ_BDM(12,JO).NE.NABSI .AND. I_CQ_BDM(13,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(12,JO)),INCQ(I_CQ_BDM(13,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(6,JO).NE.RABSI )
     S      ISTD = INT(Z_DONNEES(6,JO)+REPSILON)

         ZPSTA = RABSO
         ZPMER = RABSO
         ZNIVP = RABSO
         ZGEOP = RABSO
         ICQCV = 3
C
            IF ( Z_DONNEES(17,JO).NE.RABSI .AND.
     S           I_CQ_BDM(17,JO).NE.2             ) THEN
               ZPSTA = Z_DONNEES(17,JO)
               IF ( I_CQ_BDM(17,JO).NE.NABSI ) ICQCV = I_CQ_BDM(17,JO)
            ENDIF
C
            IF ( Z_DONNEES(18,JO).NE.RABSI .AND.
     S                I_CQ_BDM(18,JO).NE.2             ) THEN
               ZPMER = Z_DONNEES(18,JO)
            ENDIF
C
            IF ( Z_DONNEES(19,JO).NE.RABSI .AND.
     S           Z_DONNEES(20,JO).NE.RABSI .AND.
     S           I_CQ_BDM(19,JO).NE.2 .AND. I_CQ_BDM(20,JO).NE.2 ) THEN
               ZNIVP = Z_DONNEES(19,JO)
               ZGEOP = Z_DONNEES(20,JO)
            ENDIF

        IPRESCD = 5
        IF ( ZPSTA.NE.RABSO ) THEN
          IPRESCD = 1
        ELSE IF ( ZPMER.NE.RABSO ) THEN
          IPRESCD = 0
        ELSE IF ( Z_DONNEES(19,JO).NE.RABSI ) THEN
          IF ( NINT(Z_DONNEES(19,JO)).EQ.85000. ) THEN
            IPRESCD = 2
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.70000. ) THEN
            IPRESCD = 3
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.90000. ) THEN
            IPRESCD = 9
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.100000. ) THEN
            IPRESCD = 10
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.50000. ) THEN
            IPRESCD = 11
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.92500. ) THEN
            IPRESCD = 12
          ENDIF
        ENDIF

        ISTD = ISTD + IPRESCD*100000

!  Saisie des wagons
!  -----------------

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         INBP = 0
C
C  geopotentiel
C
            IF ( ZPMER.NE.RABSO .AND.
     S           ZALT.NE.RABSO  .AND. ZALT.LT.ZALTSY ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(3)
               ZPOB(INBP) = - ZPMER
               ZVAR(INBP) = 0.
               ICQPA      = 3
               IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPA = I_CQ_BDM(18,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( ZALT.NE.RABSO        .AND.
     S                I_CQ_BDM(16,JO).NE.2 .AND.
     S                ZPSTA.NE.RABSO            ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(3)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = ZALT * RG
               ICQPA      = 3
               IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQPA = I_CQ_BDM(16,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( ZNIVP.NE.RABSO .AND. ZGEOP.NE.RABSO ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(3)
               ZPOB(INBP) = ZNIVP
               ZVAR(INBP) = ZGEOP
               ICQPA      = 3
               IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQPA = I_CQ_BDM(20,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  temperature a 2m
C
            IF ( Z_DONNEES(25,JO).NE.RABSI .AND.
     S           I_CQ_BDM(25,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(10)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(25,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(25,JO).NE.NABSI ) ICQPA = I_CQ_BDM(25,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  humidite relative a 2m via la temperature du point de rosee a 2m
C  ajout de l'humidite specifique
C
         ZT  = RABSI
         ZTD = RABSI
C
            IF ( Z_DONNEES(25,JO).NE.RABSI .AND.
     S           Z_DONNEES(26,JO).NE.RABSI .AND.
     S           I_CQ_BDM(25,JO).NE.2       .AND.
     S           I_CQ_BDM(26,JO).NE.2       .AND.
     S           Z_DONNEES(26,JO).LE.Z_DONNEES(25,JO) ) THEN
               ZT   = Z_DONNEES(25,JO)
               ZTD  = Z_DONNEES(26,JO)
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(7)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = NINT( 100. * ( EW( ZTD ) / EW( ZT ) ) )
               ZHU        = ZVAR(INBP) / 100.
               ICQPA      = 3
               IF ( I_CQ_BDM(26,JO).NE.NABSI ) ICQPA = I_CQ_BDM(26,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
               IF ( LRH2Q .AND. ZPSTA.NE.RABSO ) THEN
                  ZDELTA = MAX( 0. , SIGN(1.,RTT-ZT) )
                  ZES    = FOEW(ZT,ZDELTA)
                  ZESOP  = ZES / ZPSTA
                  ZQS    = FOQS(ZESOP)
                  ZQ     = FOQS(ZHU*ZESOP)
                  ZHUEE  = 0.10
                  ZQEEFH = ZQS * ZHUEE
C                  ZTEE   = ...
C                  ZQEEFT = FODQS(ZQS,ZESOP,FODLEW(ZT,ZDELTA))
C                  ZQEEFT = ZQEEFT * ZHU * ZTEE
                  INBP = INBP + 1
                  IVNM(INBP) = NVNUMB(63)
                  ZPRL(INBP) = ZQEEFH
                  ZPOB(INBP) = ZPSTA
                  ZVAR(INBP) = ZQ
                  IFLG(INBP) = IFLG(INBP-1)
               ENDIF
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(23,JO).NE.RABSI .AND.
     S           Z_DONNEES(24,JO).NE.RABSI .AND.
     S           Z_DONNEES(23,JO).NE.400.   .AND.
     S           I_CQ_BDM(23,JO).NE.2       .AND.
     S           I_CQ_BDM(24,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(56)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = Z_DONNEES(24,JO)
               ZVAR(INBP) = Z_DONNEES(23,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(23,JO).NE.NABSI ) ICQPA = I_CQ_BDM(23,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  nebulosite totale
C
            IF ( Z_DONNEES(28,JO).NE.RABSI .AND.
     S           I_CQ_BDM(28,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(45)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(28,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(28,JO).NE.NABSI ) ICQPA = I_CQ_BDM(28,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  hauteur de la couche de neige
C
            IF ( Z_DONNEES(40,JO).NE.RABSI .AND.
     S           I_CQ_BDM(40,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(46)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(40,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(40,JO).NE.NABSI ) ICQPA = I_CQ_BDM(40,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  precipitations
C
            IF ( Z_DONNEES(33,JO).NE.RABSI .AND.
     S           I_CQ_BDM(33,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 6. * 3600.
               ZVAR(INBP) = Z_DONNEES(33,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(33,JO).NE.NABSI ) ICQPA = I_CQ_BDM(33,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(32,JO).NE.RABSI .AND.
     S                I_CQ_BDM(32,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 3 * 3600.
               ZVAR(INBP) = Z_DONNEES(32,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(32,JO).NE.NABSI ) ICQPA = I_CQ_BDM(32,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(34,JO).NE.RABSI .AND.
     S                I_CQ_BDM(34,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 12. * 3600.
               ZVAR(INBP) = Z_DONNEES(34,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(34,JO).NE.NABSI ) ICQPA = I_CQ_BDM(34,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(35,JO).NE.RABSI .AND.
     S                I_CQ_BDM(35,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 24. * 3600.
               ZVAR(INBP) = Z_DONNEES(35,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(35,JO).NE.NABSI ) ICQPA = I_CQ_BDM(35,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(31,JO).NE.RABSI .AND.
     S                I_CQ_BDM(31,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 3600.
               ZVAR(INBP) = Z_DONNEES(31,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(31,JO).NE.NABSI ) ICQPA = I_CQ_BDM(31,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
         INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + INBP
            ENDIF
C
 202     CONTINUE
C-----------------------------------------------------------------------
C
 300  RETURN
      END
