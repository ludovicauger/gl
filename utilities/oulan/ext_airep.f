      SUBROUTINE EXT_AIREP(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------

#include "pardimo_oulan.h"
#include "yomlwp_oulan.h"
#include "yompin_oulan.h"
#include "yomddrp_oulan.h"
#include "yomtomv_oulan.h"
#include "yomdirs_oulan.h"
#include "yomnbob_oulan.h"
#include "yomdate_oulan.h"
#include "yomcsts_oulan.h"


      PARAMETER ( JP_NBX_PAR = 5      )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(30,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(30,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

#include "yombitu_oulan.h"

      EW(T) = EXP( 60.22274788372                                    -
     S             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -
     S             ( 6822.400210096 -
     S               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -
     S             ALOG(T)*( 5.139266694451 -
     S               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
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
      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE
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
         DO J1=1,30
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
         IF ( Z_DONNEES(16,JO).EQ.RABSI .OR.
     S        I_CQ_BDM(16,JO).EQ.2            ) GOTO 202
C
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
         IOTP = NAIREP
         ZLAT = Z_DONNEES(13,JO)
         ZLON = Z_DONNEES(14,JO)
         IF ( I_CQ_BDM(13,JO).EQ.2 .OR. I_CQ_BDM(14,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         IZERO   = 0
         IPHVOL  = 7
         ISYSNAV = 7
         IF (Z_DONNEES(15,JO).NE.RABSI) IPHVOL  = NINT(Z_DONNEES(15,JO))
         IF ( IPHVOL.NE.3 .AND. IPHVOL.NE.4 .AND. IPHVOL.NE.5 .AND.
     S        IPHVOL.NE.6 ) IPHVOL = 7
         IF (Z_DONNEES( 2,JO).NE.RABSI) ISYSNAV = NINT(Z_DONNEES( 2,JO))
         CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,ISYSNAV,IPHVOL,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES( 8,JO) ) * 10000  +
     S          NINT( Z_DONNEES( 9,JO) ) * 100    +
     S          NINT( Z_DONNEES(10,JO) )
         IETM = NINT( Z_DONNEES(11,JO) ) * 10000  +
     S          NINT( Z_DONNEES(12,JO) ) * 100
         IVALCL = NINT( Z_DONNEES(1,JO) )
         INOCL  = IVALCL / 1000
         ILNCL  = MOD( IVALCL , 1000 )
C
            IF ( ILNCL.GE.8 ) THEN
               CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
            ELSE
               CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
            ENDIF
C
         ZALT = Z_DONNEES(16,JO)
C
         IF ( I_CQ_BDM(13,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(13,JO))
         IF ( I_CQ_BDM(14,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(14,JO))
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(16,JO))
         IF ( I_CQ_BDM(8,JO).NE.NABSI .AND. I_CQ_BDM(9,JO).NE.NABSI
     S        .AND. I_CQ_BDM(10,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(8,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM( 9,JO)) ,
     S                           INCQ(I_CQ_BDM(10,JO)) ) )
         IF ( I_CQ_BDM(11,JO).NE.NABSI .AND. I_CQ_BDM(12,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(11,JO)),INCQ(I_CQ_BDM(12,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT

         IF ( Z_DONNEES(6,JO).NE.RABSI )
     S   ISTD = INT(Z_DONNEES(6,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres

         ZPRESS = Z_DONNEES(16,JO)
         ICQCV  = 3
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQCV  = I_CQ_BDM(16,JO)
         INBP   = 0
C
C  temperature
C
            IF ( Z_DONNEES(17,JO).NE.RABSI .AND.
     S           I_CQ_BDM(17,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(8)
               ZPOB(INBP) = ZPRESS
               ZVAR(INBP) = Z_DONNEES(17,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(17,JO).NE.NABSI ) ICQPA = I_CQ_BDM(17,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,13)
            ENDIF
C
C  humidite relative via la temperature du point de rosee
C
         ZT  = RABSI
         ZTD = RABSI
C
            IF ( Z_DONNEES(17,JO).NE.RABSI .AND.
     S           Z_DONNEES(18,JO).NE.RABSI .AND.
     S           I_CQ_BDM(17,JO).NE.2       .AND.
     S           I_CQ_BDM(18,JO).NE.2       .AND.
     S           Z_DONNEES(18,JO).LE.Z_DONNEES(17,JO) ) THEN
               ZT   = Z_DONNEES(17,JO)
               ZTD  = Z_DONNEES(18,JO)
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(5)
               ZPOB(INBP) = ZPRESS
               ZVAR(INBP) = NINT( 100. * ( EW( ZTD ) / EW( ZT ) ) )
               ICQPA      = 3
               IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPA = I_CQ_BDM(18,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,13)
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(20,JO).NE.RABSI .AND.
     S           Z_DONNEES(21,JO).NE.RABSI .AND.
     S           Z_DONNEES(20,JO).NE.400.   .AND.
     S           I_CQ_BDM(20,JO).NE.2       .AND.
     S           I_CQ_BDM(21,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(1)
               ZPOB(INBP) = ZPRESS
               ZPRL(INBP) = Z_DONNEES(21,JO)
               ZVAR(INBP) = Z_DONNEES(20,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQPA = I_CQ_BDM(20,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,13)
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
               KNBWAG  = KNBWAG + 1
            ENDIF
C
 202     CONTINUE
C
C-----------------------------------------------------------------------
C
 300  RETURN
      END
