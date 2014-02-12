      SUBROUTINE EXT_LAM_TEMP(KNBMESS,KNBMECR,CDTYPM,KNBWAG,            &
     &                    PLATN,PLATS,PLONO,PLONE,KPLEIN,input)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)


#include "oulan_pardimo.h"
#include "oulan_yompin.h"
#include "oulan_yomtomv.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"
#include "oulan_nadirs.h"

      PARAMETER ( JP_NBX_LEV =  12000  )
      INTEGER    KNBMESS
      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(JP_NBX_LEV,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_NBX_LEV,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
!============================================================
      character(len=*)  input

      INTEGER idate(KNBMESS,6)
      REAL     ZALTA(KNBMESS),                                          &
     &         ZLATA(KNBMESS),                                          &
     &         ZLONA(KNBMESS)
      INTEGER  INBNIVA(KNBMESS),                                        &
     &         ITYPSTA(KNBMESS)
      INTEGER  IPRES(KNBMESS,JP_NBX_LEV),IGEO(KNBMESS,JP_NBX_LEV),      &
     &         ITEMP(KNBMESS,JP_NBX_LEV),IDEW(KNBMESS,JP_NBX_LEV),      &
     &         IDIR(KNBMESS,JP_NBX_LEV),IWSP(KNBMESS,JP_NBX_LEV),       &
     &         ILAT(KNBMESS,JP_NBX_LEV),ILON(KNBMESS,JP_NBX_LEV),       &
     &         ITIM(KNBMESS,JP_NBX_LEV),ISGN(KNBMESS,JP_NBX_LEV)

      CHARACTER*5 CINDIC(KNBMESS)
      CHARACTER*10 CLDATE
      CHARACTER*8 CDAT
      CHARACTER*6 CETM
      CHARACTER   CDDATDEB(3)*14,CDDATFIN(3)*14

!============================================================

      CHARACTER  CLINDIC*12
      INTEGER    IVNM(JP_NBX_LEV),IFLG(JP_NBX_LEV),INCQ(0:3)
      REAL       ZPOB(JP_NBX_LEV),ZPRL(JP_NBX_LEV),ZVAR(JP_NBX_LEV)
      REAL       ZLTI(JP_NBX_LEV),ZLNI(JP_NBX_LEV),ZTMI(JP_NBX_LEV)

      REAL       ZPSTD(19)
      INTEGER    IPSTD(5)


#include "oulan_yomfthermo.h"
#include "oulan_yombitu.h"

      EW(T) = EXP( 60.22274788372                                       &
     &             - 6822.400210096/T - 5.139266694451*ALOG(T) )

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

      ZPSTD( 1) = 100000.
      ZPSTD( 2) =  95000.
      ZPSTD( 3) =  92500.
      ZPSTD( 4) =  90000.
      ZPSTD( 5) =  85000.
      ZPSTD( 6) =  70000.
      ZPSTD( 7) =  60000.
      ZPSTD( 8) =  50000.
      ZPSTD( 9) =  40000.
      ZPSTD(10) =  30000.
      ZPSTD(11) =  25000.
      ZPSTD(12) =  20000.
      ZPSTD(13) =  15000.
      ZPSTD(14) =  10000.
      ZPSTD(15) =   7000.
      ZPSTD(16) =   5000.
      ZPSTD(17) =   3000.
      ZPSTD(18) =   2000.
      ZPSTD(19) =   1000.

      IPSTD(1)  = 100000
      IPSTD(2)  =  95000
      IPSTD(3)  =  92500
      IPSTD(4)  =  90000
      IPSTD(5)  =  85000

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
        CL_DONNEES(1,J2)  = '                              '//          &
     &    '                                                     '
        CL_DONNEES(2,J2)  = '                              '//          &
     &    '                                                     '
        CL_DONNEES(3,J2)  = '                              '//          &
     &    '                                                     '
        CL_DONNEES(4,J2)  = '                              '//          &
     &    '                                                     '
        CL_DONNEES(5,J2)  = '                              '//          &
     &    '                                                     '
        DO J1=1,JP_NBX_LEV
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

!      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,&
!     &                       CL_MAX_DATE , CL_AUTORISATION ,            &
!     &                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,           &
!     &                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,  &
!     &                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,    &
!     &                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,      &
!     &                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,  &
!     &                       I_NBRE_STAT , I_CODE_RETOUR_EXT )

!-------------------- FORMAT

!---  NETCDF
!      CALL EXT_TEMP_NETCDF(ZALTA,ZLATA,ZLONA,INDIC,INBNIVA,             &
!     &           IPRES,IGEO,ITEMP,IDEW,IDIR,IWSP,ISGN,idate,            &
!     &           ITYPSTA,I_NB_MESS,I_CODE_RETOUR_EXT,                   &
!     &            input)

!---  BUFR

      WRITE(CLDATE,'(I8.8,I2.2)') NDATE,NRESO

      CALL EXT_TEMP_BUFR(KNBMESS,ZALTA,ZLATA,ZLONA,CINDIC,              &
     &           INBNIVA,IPRES,IGEO,ITEMP,IDEW,IDIR,IWSP,ISGN,          &
     &           ILAT, ILON, ITIM,                                      &
     &           IDATE,LNEWTEMPBUFR,                                     &
     &           ITYPSTA,I_NB_MESS,I_CODE_RETOUR_EXT,                   &
     &           PLATN,PLATS,PLONO,PLONE,CLDATE,input)
!------------------------------------------------------------

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      write(*,*) 'Nombre total d observation extraites = ',I_NB_MESS

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.                                 &
     &     I_CODE_RETOUR_EXT.NE.1       ) THEN
        PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,            &
     &         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------
!  Traitements
!  -----------

      OBS_BCLE: DO JO=1,I_NB_MESS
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
        CLINDIC = " '        '"  !12H '        '
        CLLAT   = '           '  !12H
        CLLON   = '           '  !12H
        ICQLAT  = 1
        ICQLON  = 1
        ICQDAT  = 1
        ICQETM  = 1
        ICQALT  = 1

        DO JA=1,JP_NBX_LEV
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NTEMP
        ZLAT = ZLATA(JO)      !Z_DONNEES(19,JO)
        ZLON = ZLONA(JO)      !Z_DONNEES(20,JO)
!        IF ( I_CQ_BDM(19,JO).EQ.2 .OR. I_CQ_BDM(20,JO).EQ.2 )           &
!     &    CYCLE OBS_BCLE

        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH   = 0
        IZERO  = 0
        ITYPRS = 255
!        IF (Z_DONNEES(12,JO).NE.RABSI) ITYPRS = NINT(Z_DONNEES(12,JO))
        ITYPRS = ITYPSTA(JO)
        CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPRS,IZERO,IZERO,IZERO,         &
     &                     IZERO,IZERO,IZERO,ZLAT,IOCH)

        IDAT = IDATE(JO,1)* 10000  +                                    &!NINT( Z_DONNEES(14,JO) ) * 10000  +
     &         IDATE(JO,2)* 100    +                                    &!NINT( Z_DONNEES(15,JO) ) * 100    +
     &         IDATE(JO,3)             !NINT( Z_DONNEES(16,JO) )
        IETM = IDATE(JO,4)* 10000  +                                    &!NINT( Z_DONNEES(17,JO) ) * 10000  +
     &         IDATE(JO,5)* 100    +                                    &!NINT( Z_DONNEES(18,JO) ) * 100
     &         IDATE(JO,6)


!        IF ( Z_DONNEES(3,JO).EQ.RABSI ) THEN
!          IINDIC = NINT( Z_DONNEES(1,JO) ) * 1000  +                    &
!     &             NINT( Z_DONNEES(2,JO) )

          CLINDIC(3:7)=CINDIC(JO)     !IINDIC
!         WRITE(722,*) trim(CLINDIC(3:7)),' ',ITYPRS

!        ELSE
!          IVALCL = NINT( Z_DONNEES(3,JO) )
!          INOCL  = IVALCL / 1000
!          ILNCL  = MOD( IVALCL , 1000 )
!          IF ( ILNCL.GE.8 ) THEN
!            CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
!          ELSE
!            CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
!          ENDIF
!        ENDIF

!        IF ( Z_DONNEES(21,JO).NE.RABSI ) ZALT = Z_DONNEES(21,JO)

         IF (ZALTA(JO).NE.999999.) ZALT = ZALTA(JO)


!        IF ( I_CQ_BDM(19,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(19,JO))
!        IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(20,JO))
!        IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(21,JO))
!        IF ( I_CQ_BDM(14,JO).NE.NABSI .AND. I_CQ_BDM(15,JO).NE.NABSI    &
!     &       .AND. I_CQ_BDM(16,JO).NE.NABSI )                           &
!     &    ICQDAT = MAX0( INCQ(I_CQ_BDM(14,JO)) ,                        &
!     &                   MAX0( INCQ(I_CQ_BDM(15,JO)) ,                  &
!     &                         INCQ(I_CQ_BDM(16,JO)) ) )
!        IF ( I_CQ_BDM(17,JO).NE.NABSI .AND. I_CQ_BDM(18,JO).NE.NABSI )  &
!     &    ICQETM = MAX0(INCQ(I_CQ_BDM(17,JO)),INCQ(I_CQ_BDM(18,JO)))
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +    &
     &         ICQLAT

!        IF ( Z_DONNEES(7,JO).NE.RABSI )                                 &
!     &    ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

         ISTD = 0 !ROGER

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit     5     niveau significatif en vent
!     bit     6     niveau significatif en temperature
!     bit     7     niveau de vent maximal
!     bit     8     niveau tropopause
!     bit     9     niveau standard
!     bit    10     niveau de surface
!     bit    11     information manquante
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres
!     bits 14 et 15 = 0 si partie A
!                   = 1 si partie B
!                   = 2 si partie C
!                   = 3 si partie D

        INBNIV = INBNIVA(JO)        !INT( Z_DONNEES(33,JO) )
        IF ( INBNIV.EQ.0 .OR. INBNIV.EQ.NABSI ) CYCLE OBS_BCLE
        INBP = 0

!  temperature de surface de la mer

!        IF ( Z_DONNEES(32,JO).NE.RABSI .AND.                            &
!     &       I_CQ_BDM(32,JO).NE.2             ) THEN
!          IF ( ZSURF(JO,1).NE.999999..AND.ZSURF(JO,2)                   &
!     &        .NE.999999.                       ) THEN
!
!          IF (ZSURF(JO,2).NE.999999) THEN
!          INBP = INBP + 1
!          IVNM(INBP) = NVNUMB(12)
!          ZVAR(INBP) = ZSURF(JO,2)/100.       !Z_DONNEES(32,JO)
!          ICQPA      = 3
!          IF ( I_CQ_BDM(32,JO).NE.NABSI ) ICQPA = I_CQ_BDM(32,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,10)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
!          IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
!          IFLG(INBP) = 3680
!        ENDIF

        PAR_BCLE: DO JN=1,INBNIV
          ID = 33 + (JN-1)*7
!          IF ( Z_DONNEES(ID+1,JO).EQ.RABSI .OR.                         &
!     &         I_CQ_BDM(ID+1,JO).EQ.2               ) CYCLE PAR_BCLE

          IF( IPRES(JO,JN).EQ.0) CYCLE PAR_BCLE

          ZPNIV = FLOAT(IPRES(JO,JN))    !Z_DONNEES(ID+1,JO)
          IF(ILAT(JO,JN).GE.999999) THEN
            ZLTIN= 0.0
          ELSE
            ZLTIN = FLOAT(ILAT(JO,JN))/100000.0    !Z_DONNEES(ID+1,JO)
          ENDIF
          IF(ILAT(JO,JN).GE.999999) THEN
            ZLNIN= 0.0
          ELSE
            ZLNIN = FLOAT(ILON(JO,JN))/100000.0    !Z_DONNEES(ID+1,JO)
          ENDIF
          IF(ITIM(JO,JN).GE.999999) THEN
            ZTMIN= 0.0
          ELSE
            ZTMIN = ITIM(JO,JN)                    !Z_DONNEES(ID+1,JO)
          ENDIF
!          ICQNV = INT(Z_DONNEES(ID+2,JO))/100.  ! ROGER
!          INSTD = KBITLU(ICQNV,6,1)
!          ISURF = KBITLU(ICQNV,7,1)
          IF ( ZPNIV.GE.10000. ) THEN
            IF(ISGN(JO,JN).EQ.1) THEN  !IF ( INSTD.EQ.1 ) THEN
              IPART = 0
            ELSE
              IPART = 1
            ENDIF
          ELSE
            IF(ISGN(JO,JN).EQ.1) THEN  ! IF ( INSTD.EQ.1 ) THEN
              IPART = 2
            ELSE
              IPART = 3
            ENDIF
          ENDIF
          ICQCV = 3
!          IF ( I_CQ_BDM(ID+1,JO).NE.NABSI ) ICQCV = I_CQ_BDM(ID+1,JO)

!  geopotentiel

         IF(.TRUE.) THEN

!          IF (Z_DONNEES(ID+3,JO).NE.RABSI .AND.                         &
!     &         I_CQ_BDM(ID+3,JO).NE.2             ) THEN

           IF( IGEO(JO,JN).NE.999999 .AND. ISGN(JO,JN).EQ.1 ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(3)
            ZPOB(INBP) = ZPNIV
            ZLTI(INBP) = ZLTIN
            ZLNI(INBP) = ZLNIN
            ZTMI(INBP) = ZTMIN
            ZPRL(INBP) = RABSO
            ZVAR(INBP) = IGEO(JO,JN)/100.     !Z_DONNEES(ID+3,JO)
            ICQPA      = 3
!            IF ( I_CQ_BDM(ID+3,JO).NE.NABSI )                           &
!     &           ICQPA = I_CQ_BDM(ID+3,JO)
            IF(JN.EQ.1.AND.ISGN(JO,JN).EQ.0) THEN
               IFLG(INBP) = 3680
            ELSE
               IFLG(INBP) = 2560
            ENDIF
            !IFLG(INBP) = 0
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN, 6)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            !IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF


         ENDIF

!  temperature

!          IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.                        &
!     &         I_CQ_BDM(ID+4,JO).NE.2             ) THEN

           IF( ITEMP(JO,JN).NE.999999) THEN

            INBP = INBP + 1
!            IF ( ISURF.EQ.1 ) THEN
            IF( ISGN(JO,JN).EQ.0) THEN
              IVNM(INBP) = NVNUMB(10)
              IF(JN.EQ.1.AND.ISGN(JO,JN).EQ.0) THEN
                IFLG(INBP) = 3680
              ELSE
                IFLG(INBP) = 11360
              END IF
            ELSE
              IVNM(INBP) = NVNUMB(8)
              IF(ISGN(JO,JN).EQ.1) THEN
                IFLG(INBP) = 2560
              ELSE
                IFLG(INBP) = 10304
              ENDIF
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZLTI(INBP) = ZLTIN
            ZLNI(INBP) = ZLNIN
            ZTMI(INBP) = ZTMIN
            ZVAR(INBP) = ITEMP(JO,JN)/100.     !Z_DONNEES(ID+4,JO)
            ICQPA      = 3
!            IF ( I_CQ_BDM(ID+4,JO).NE.NABSI )                           &
!     &           ICQPA = I_CQ_BDM(ID+4,JO)
            !IFLG(INBP) = 0
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN, 6)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            !IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF

!  humidite relative via la temperature du point de rosee
!  ajout de l'humidite specifique

          ZT  = RABSI
          ZTD = RABSI

!          IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.                        &
!     &         Z_DONNEES(ID+5,JO).NE.RABSI .AND.                        &
!     &         I_CQ_BDM(ID+4,JO).NE.2       .AND.                       &
!     &         I_CQ_BDM(ID+5,JO).NE.2       .AND.                       &
!     &         Z_DONNEES(ID+5,JO).LE.Z_DONNEES(ID+4,JO) ) THEN

          IF( ITEMP(JO,JN).NE.999999 .AND. ITEMP(JO,JN).GE.10000 .AND.  &
     &         IDEW(JO,JN).NE.999999 .AND.  IDEW(JO,JN).GE.10000 ) THEN


            ZT   = ITEMP(JO,JN)/100.       !Z_DONNEES(ID+4,JO)
            ZTD  = IDEW(JO,JN)/100.        !Z_DONNEES(ID+5,JO)
            INBP = INBP + 1
!            IF ( ISURF.EQ.1 ) THEN
            IF ( ISGN(JO,JN).EQ.0) THEN
              IVNM(INBP) = NVNUMB(7)
              IF(JN.EQ.1.AND.ISGN(JO,JN).EQ.0) THEN
                IFLG(INBP) = 3680
              ELSE
                IFLG(INBP) = 11360
              END IF
            ELSE
              IVNM(INBP) = NVNUMB(5)
              IF ( ISGN(JO,JN).EQ.1) THEN
                 IFLG(INBP) = 2560
              ELSE
                 IFLG(INBP) = 10304
              ENDIF
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZLTI(INBP) = ZLTIN
            ZLNI(INBP) = ZLNIN
            ZTMI(INBP) = ZTMIN
            ZVAR(INBP) = NINT( 100. * ( EW(ZTD) / EW(ZT) ) )
            ZHU        = ZVAR(INBP) / 100.
            ICQPA      = 3
!            IF ( I_CQ_BDM(ID+5,JO).NE.NABSI )                           &
!     &        ICQPA = I_CQ_BDM(ID+5,JO)
            !IFLG(INBP) = 0
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN, 6)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            !IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
            IF ( LRH2Q ) THEN
              ZDELTA = MAX( 0. , SIGN(1.,RTT-ZT) )
              ZES    = FOEW(ZT,ZDELTA)
              ZESOP  = ZES / ZPNIV
              ZQS    = FOQS(ZESOP)
              ZQ     = FOQS(ZHU*ZESOP)
              ZHUEE  = 0.14
              ZQEEFH = ZQS * ZHUEE
!             ZTEE   = ...
!             ZQEEFT = FODQS(ZQS,ZESOP,FODLEW(ZT,ZDELTA))
!             ZQEEFT = ZQEEFT * ZHU * ZTEE
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(63)
              ZPRL(INBP) = ZQEEFH
              ZPOB(INBP) = ZPNIV
              ZLTI(INBP) = ZLTIN
              ZLNI(INBP) = ZLNIN
              ZTMI(INBP) = ZTMIN
              ZVAR(INBP) = ZQ
              IFLG(INBP) = IFLG(INBP-1)
            ENDIF
          ENDIF

!  direction et force du vent

!          IF ( Z_DONNEES(ID+6,JO).NE.RABSI .AND.                        &
!     &         Z_DONNEES(ID+7,JO).NE.RABSI .AND.                        &
!     &         Z_DONNEES(ID+6,JO).NE.400.   .AND.                       &
!     &         I_CQ_BDM(ID+6,JO).NE.2       .AND.                       &
!     &         I_CQ_BDM(ID+7,JO).NE.2             ) THEN


           IF( IDIR(JO,JN).NE.999999.AND.                               &
     &             IWSP(JO,JN).NE.999999) THEN

            INBP = INBP + 1
!            IF ( ISURF.EQ.1 ) THEN
            IF ( ISGN(JO,JN).EQ.0) THEN
              IVNM(INBP) = NVNUMB(56)
              IF(JN.EQ.1.AND.ISGN(JO,JN).EQ.0) THEN
                IFLG(INBP) = 3680
              ELSE
                IFLG(INBP) = 10272
              END IF
            ELSE
              IVNM(INBP) = NVNUMB(1)
              IF (ISGN(JO,JN).EQ.1) THEN
                 IFLG(INBP) = 2560
              ELSE
                 IFLG(INBP) = 10272
              ENDIF
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZLTI(INBP) = ZLTIN
            ZLNI(INBP) = ZLNIN
            ZTMI(INBP) = ZTMIN
            ZPRL(INBP) = IWSP(JO,JN)/100.     !Z_DONNEES(ID+7,JO)
            ZVAR(INBP) = IDIR(JO,JN)/100.     !Z_DONNEES(ID+6,JO)
            ICQPA      = 3
!            IF ( I_CQ_BDM(ID+6,JO).NE.NABSI )                           &
!     &        ICQPA = I_CQ_BDM(ID+6,JO)
            !IFLG(INBP) = 0
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN, 5)
            !IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            !IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF

        ENDDO PAR_BCLE

        INLV = INBP
        IF ( LNEWTEMPBUFR ) THEN
          IRLN = NCILET + NCILBO
        ELSE
          IRLN = NCILET + INLV*NCILBO
        ENDIF
!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
! IRLN   : record length
! IOTP   : observation type
! IOCH   : observation sub-type
! CLLAT  : lat
! CLLON  : lon
! CLINDIC: station id
! IDAT   : date
! IETM   : time
! ZALT   : station height
! INLV   : level number
! ISTD   : ????
!
! IVNM(J): variable number
! ZPOB(J): observation pressure
! ZPRL(J):
! ZVAR(J): variable value
! IFLG(J): flag
          IF ( LNEWTEMPBUFR ) THEN
            DO J=1,INBP
!
! USE OULAN "OBS WINDOW CALCULATOR" TO CALCULATE TIME INCREMENTS
!
              CALL OULAN_FOUR(IDATE(JO,1),IDATE(JO,2),IDATE(JO,3),IDATE(JO,4),&
     &                        IZERO,IDATE(JO,5)+INT(ZTMI(J)/60), &
     &                        IZERO,IZERO,&
     &                        CDATDEB,CDATFIN)
              READ (CDATFIN(1)(1:8),'(I8.8)')IDAT
              READ (CDATFIN(1)(9:14),'(I6.6)')IETM
              WRITE (CLLAT(2:11),'(F10.5)') ZLAT+ZLTI(J)
              WRITE (CLLON(2:11),'(F10.5)') ZLON+ZLNI(J)
              WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC
              WRITE (NULOBI,*) IDAT,IETM,ZALT,'1',IRFL,ISTD
              WRITE (NULOBI,*) IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),         &
     &                     IFLG(J)
            END DO
          ELSE
            WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC
            WRITE (NULOBI,*) IDAT,IETM,ZALT,INLV,IRFL,ISTD
            DO J=1,INBP
              WRITE (NULOBI,*) IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),         &
     &                     IFLG(J)
            END DO
          ENDIF
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

      RETURN
      END
