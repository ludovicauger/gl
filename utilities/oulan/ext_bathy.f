      SUBROUTINE EXT_BATHY(KLON,KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------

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
      PARAMETER ( JP_NBX_PAR = 5      )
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
      INTEGER    I_CQ_BDM(KLON,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(KLON,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

#include "yombitu_oulan.h"

      KNBMECR = 0
      KPLEIN  = 0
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
         DO J1=1,KLON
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
         IOTP = NDRIBU
         ZLAT = Z_DONNEES(16,JO)
         ZLON = Z_DONNEES(17,JO)
         IF ( I_CQ_BDM(16,JO).EQ.2 .OR. I_CQ_BDM(17,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         ITYPSTA = 3
         IZERO   = 0
         CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPSTA,IZERO,IZERO,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES(11,JO) ) * 10000  +
     S          NINT( Z_DONNEES(12,JO) ) * 100    +
     S          NINT( Z_DONNEES(13,JO) )
         IETM = NINT( Z_DONNEES(14,JO) ) * 10000  +
     S          NINT( Z_DONNEES(15,JO) ) * 100
C
            IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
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
            ELSE
               IZOMM  = 0
               ISZOMM = 0
               IDBUOY = 0
C
                  IF ( Z_DONNEES(2,JO).NE.RABSI ) THEN
                     IZOMM = NINT(Z_DONNEES(2,JO))
                     IF ( IZOMM.EQ.0 ) IZOMM = 7
                  ENDIF
C
               IF ( Z_DONNEES(3,JO).NE.RABSI )
     S            ISZOMM = NINT(Z_DONNEES(3,JO))
               IF ( Z_DONNEES(4,JO).NE.RABSI )
     S            IDBUOY = NINT(Z_DONNEES(4,JO))
               IINDIC = IZOMM*10000 + ISZOMM*1000 + IDBUOY
               WRITE (CLINDIC(3:7),'(I5.5)') IINDIC
            ENDIF
C
         ZALT = RABSO
C
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(16,JO))
         IF ( I_CQ_BDM(17,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(17,JO))
         IF ( I_CQ_BDM(11,JO).NE.NABSI .AND. I_CQ_BDM(12,JO).NE.NABSI
     S        .AND. I_CQ_BDM(13,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(11,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM(12,JO)) ,
     S                           INCQ(I_CQ_BDM(13,JO)) ) )
         IF ( I_CQ_BDM(14,JO).NE.NABSI .AND. I_CQ_BDM(15,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(14,JO)),INCQ(I_CQ_BDM(15,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(8,JO).NE.RABSI )
     S      ISTD = INT(Z_DONNEES(8,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         ZPSTA = RABSO
         ICQCV = 3
         INBP  = 0
C
            IF (CDTYPM.EQ.'BATHY     ' ) THEN
               IDDD  = 18
               IDFF  = 19
               IDTSM = 23
            ELSE IF ( CDTYPM.EQ.'TESAC     ' ) THEN
               IDDD  = 19
               IDFF  = 20
               IDTSM = 24
            ENDIF
C
C
C  temperature a 2m
C
            IF ( Z_DONNEES(21,JO).NE.RABSI .AND.
     S           I_CQ_BDM(21,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(10)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(21,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQPA = I_CQ_BDM(21,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(IDDD,JO).NE.RABSI .AND.
     S           Z_DONNEES(IDFF,JO).NE.RABSI .AND.
     S           Z_DONNEES(IDDD,JO).NE.400.   .AND.
     S           I_CQ_BDM(IDDD,JO).NE.2       .AND.
     S           I_CQ_BDM(IDFF,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(56)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = Z_DONNEES(IDFF,JO)
               ZVAR(INBP) = Z_DONNEES(IDDD,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(IDDD,JO).NE.NABSI )
     S            ICQPA = I_CQ_BDM(IDDD,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  temperature de surface de la mer
C
            IF ( Z_DONNEES(IDTSM+1,JO).EQ.0.     .AND.
     S           Z_DONNEES(IDTSM+2,JO).NE.RABSI .AND.
     S           I_CQ_BDM(IDTSM+1,JO).NE.2       .AND.
     S           I_CQ_BDM(IDTSM+2,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(12)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(IDTSM+2,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(IDTSM+2,JO).NE.NABSI )
     S            ICQPA = I_CQ_BDM(IDTSM+2,JO)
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
C
C-----------------------------------------------------------------------
C
 300  RETURN
      END
