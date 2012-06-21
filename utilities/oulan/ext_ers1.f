      SUBROUTINE EXT_ERS1(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                    PLATN,PLATS,PLONO,PLONE,KPLEIN)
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
      PARAMETER ( JP_NBX_PAR = 30      , JP_DIM_STRUCT = 59*361       )
C
      CHARACTER  CLLAT            * 12 , CLLON                     * 12
      CHARACTER  CDTYPM           * 10
C
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(JP_DIM_STRUCT,KNBMESS)
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER CLINDIC*12
      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER   INCQ(0:3),ICODL(0:3),ICODC(0:18)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

#include "yombitu_oulan.h"

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
      ICODL(0) = 0
      ICODL(1) = 1
      ICODL(2) = 0
      ICODL(3) = 0
C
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
C
      ICQUN     = 1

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
      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS
      I_NB_MESS_DEM       = KNBMECR
C
      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE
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
        DO J1=1,JP_DIM_STRUCT
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO
C
      KNBMECR = 0
      KPLEIN  = 0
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
      PRINT *,' I_NB_MESS ',i_nb_mess
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 400
         ENDIF
C
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
      INBLT = 0
C
      DO 209 JOP=1,I_NB_MESS
        IMDT = (JOP-1)*361
        IFIN = 361
        IYET = I_NB_MESS_DEM - IMDT
        IF ( IYET.LT.361 ) IFIN = IYET
        ILAV = 0
        DO 208 JO=1,IFIN
          INOL = (JO-1)/19 + 1
          IF ( INOL.NE.ILAV ) THEN
            ILAV  = INOL
            INBLT = INBLT + 1
          ENDIF
          ILR = MOD( INBLT , 4 )
          ICR = MOD( JO , 19 )
          IF ( ICODL(ILR).NE.1 .OR. ICODC(ICR).NE.1 ) GOTO 208
          JOD = (JO-1)*59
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
C
          DO JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
          ENDDO
C
C  Saisie de la locomotive
C
         IOTP = NSCATT
         ZLAT = Z_DONNEES(JOD+35,JOP)
         ZLON = Z_DONNEES(JOD+36,JOP)
         IF ( I_CQ_BDM(JOD+35,JOP).EQ.2 .OR.
     &        I_CQ_BDM(JOD+36,JOP).EQ.2 ) GOTO 208
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
C
         CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,IZERO,
     &                     IZERO,IZERO,IZERO,ZLAT,IOCH)
C
         IDAT = NINT( Z_DONNEES(JOD+29,JOP) ) * 10000  +
     &          NINT( Z_DONNEES(JOD+30,JOP) ) * 100    +
     &          NINT( Z_DONNEES(JOD+31,JOP) )
         IETM = NINT( Z_DONNEES(JOD+32,JOP) ) * 10000  +
     &          NINT( Z_DONNEES(JOD+33,JOP) ) * 100    +
     &          NINT( Z_DONNEES(JOD+34,JOP) )
C
            IF ( Z_DONNEES(JOD+2,JOP).NE.RABSI ) THEN
               IINDIC = NINT( Z_DONNEES(JOD+2,JOP) )
               WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
            ELSE
               GOTO 208
            ENDIF
C
         IF ( I_CQ_BDM(JOD+35,JOP).NE.NABSI )
     &     ICQLAT = INCQ(I_CQ_BDM(JOD+35,JOP))
         IF ( I_CQ_BDM(JOD+36,JOP).NE.NABSI )
     &     ICQLON = INCQ(I_CQ_BDM(JOD+36,JOP))
         IF ( I_CQ_BDM(JOD+29,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+30,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+31,JOP).NE.NABSI )
     &      ICQDAT = MAX0( INCQ(I_CQ_BDM(JOD+29,JOP)) ,
     &                     MAX0( INCQ(I_CQ_BDM(JOD+30,JOP)) ,
     &                           INCQ(I_CQ_BDM(JOD+31,JOP)) ) )
         IF ( I_CQ_BDM(JOD+32,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+33,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+34,JOP).NE.NABSI )
     &      ICQETM = MAX0( INCQ(I_CQ_BDM(JOD+32,JOP)) ,
     &                     MAX0( INCQ(I_CQ_BDM(JOD+33,JOP)) ,
     &                           INCQ(I_CQ_BDM(JOD+34,JOP)) ) )
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &          ICQLAT
C
         IF ( Z_DONNEES(JOD+10,JOP).NE.RABSI )
     &      ISTD = INT(Z_DONNEES(JOD+10,JOP)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         INBP  = 0
         ICQCV = 3
         ICQPA = 3
C
C  direction et force du vent
C
         IF ( Z_DONNEES(JOD+55,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+56,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+55,JOP).NE.400.    .AND.
     &        I_CQ_BDM(JOD+55,JOP).NE.2        .AND.
     &        I_CQ_BDM(JOD+56,JOP).NE.2        .AND.
     &        NINT(Z_DONNEES(JOD+59,JOP)).EQ.0       ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(62)
            ZPRL(INBP) = Z_DONNEES(JOD+55,JOP)
            ZVAR(INBP) = Z_DONNEES(JOD+56,JOP)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
         ENDIF
C
         IF ( Z_DONNEES(JOD+57,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+58,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+57,JOP).NE.400.    .AND.
     &        I_CQ_BDM(JOD+57,JOP).NE.2        .AND.
     &        I_CQ_BDM(JOD+58,JOP).NE.2        .AND.
     &        NINT(Z_DONNEES(JOD+59,JOP)).EQ.0       ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(62)
            ZPRL(INBP) = Z_DONNEES(JOD+57,JOP)
            ZVAR(INBP) = Z_DONNEES(JOD+58,JOP)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
         ENDIF
C
 207     INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + 1
            ENDIF
C
 208    CONTINUE
C
 209  CONTINUE
C
      IF ( KNBMECR.EQ.I_NB_MESS_DEM ) KPLEIN = KNBMECR
C
C-----------------------------------------------------------------------
C
C  Impressions
C  -----------
C
 300  CONTINUE
C
C-----------------------------------------------------------------------
C
 400  RETURN
      END
