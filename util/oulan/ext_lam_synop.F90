      SUBROUTINE EXT_LAM_SYNOP(KNBMESS,KNBMECR,CDTYPM,KNBWAG,KAUSTRA,   &
     &           PLATN,PLATS,PLONO,PLONE,KPLEIN,input)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)


#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"
#include "oulan_nadirs.h"

      PARAMETER ( JP_NBX_PAR = 15     )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

!      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS            *   20
!      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE             *   14
!      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)       *   15
!      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(5,KNBMESS)   *   80
!      CHARACTER  CL_AUTORISATION  *  30
!      CHARACTER  CL_FROM          * 127 , CL_ORDER                *  127
!      CHARACTER  CL_BASE          *   1 , CL_WHERE                * 1023
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(150,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(150,KNBMESS)

!      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
!      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
!
!==================================================
        character(len=*) input
        PARAMETER ( NSTA = 50000    )
        REAL ZLATA(KNBMESS),ZLONA(KNBMESS),                             &
     &     ZALTA(KNBMESS),ZPMERA(KNBMESS),ZPSTAA(KNBMESS),ZT2M(KNBMESS),&
     &     ZDEW2M(KNBMESS),ZDIR(KNBMESS),ZWSP(KNBMESS),ZNEB(KNBMESS),   &
     &     ZPRE(KNBMESS),ZSNOW(KNBMESS)

        INTEGER ITYPSTAA(KNBMESS),INDIC(KNBMESS),IGEO(KNBMESS)
        INTEGER     idate(KNBMESS,6),jj
        CHARACTER*5 CINDIC(KNBMESS),CTEMP
        CHARACTER*10 CLDATE

!==================================================


#include "oulan_yomfthermo.h"
#include "oulan_yombitu.h"

      EW(T) = EXP( 60.22274788372                                    -  &
     &             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -  &
     &             ( 6822.400210096 -                                   &
     &               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -  &
     &             ALOG(T)*( 5.139266694451 -                           &
     &               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )

      KNBMECR = 0
      KPLEIN  = 0

      ZALTSY  = 500.

!      DO J=1,127
!        CL_FROM(J:J)  = ' '
!        CL_ORDER(J:J) = ' '
!      ENDDO

!      DO J=1,1023
!        CL_WHERE(J:J) = ' '
!      ENDDO

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

!      CL_TYPE_MESS( 1:10) = CDTYPM
!      CL_TYPE_MESS(11:20) = '          '
!      CL_VERS_MESS        = '%                   '
!      CL_AUTORISATION     = 'OPER                          '
!      CL_LAST_ARRIVED     = 'Y'
!      CL_LISTE_STAT(1)    = 'NULL'
!      CL_LISTE_PARAM(1)   = 'NULL           '

      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS

!-----------------------------------------------------------------------

!  Extraction
!  ----------

        PRINT *,' '
        PRINT *,' Extraction des ',CDTYPM
        PRINT *,' '



!--- MODIFICATION
! WE USE ONLY BUFR FORMAT !!!!!!
!------------- BUFR

        WRITE(CLDATE,'(I8.8,I2.2)') NDATE,NRESO

          CALL EXT_SYNOP_BUFR(KNBMESS,ZLATA,ZLONA,CINDIC,ITYPSTAA,      &
     &       IGEO,ZALTA,ZPMERA,ZPSTAA,ZT2M,ZDEW2M,ZDIR,ZWSP,ZNEB,       &
     &       ZPRE,ZSNOW,I_NB_MESS,idate,                                &
     &       LNEWSYNOPBUFR,                                               &
     &       input,I_CODE_RETOUR_EXT,CLDATE,                            &
     &       PLATN,PLATS,PLONO,PLONE)

!        if (input(1:4).eq.'ship')then
!          OPEN(871,file='ship.txt')
!        else
!          OPEN(871,file='land.txt')
!        endif

!          WRITE(871,*) '***************'
!          WRITE(871,*) trim(input),' ',I_NB_MESS
!          DO JO=1,I_NB_MESS
!           WRITE(871,*) '***************'
!           WRITE(871,*) ZLATA(JO),ZLONA(JO),CINDIC(JO),                 &
!     &       ITYPSTAA(JO),IGEO(JO),ZALTA(JO),ZPMERA(JO),                &
!     &       ZPSTAA(JO),ZT2M(JO),ZDEW2M(JO),ZDIR(JO),ZWSP(JO),ZNEB(JO), &
!     &       ZPRE(JO)
!          ENDDO

!          CLOSE(871)

!
!--- END MODIFICATION

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      write(*,*) 'Nombre total d observation extraites = ',I_NB_MESS

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.                                 &
     &     I_CODE_RETOUR_EXT.NE.1       ) THEN
        PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,            &
     &         ' I_CODE_RETOUR_EXT = ',I8,/)
        RETURN
      ENDIF

      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

!      READ(CLDATE,'(I4)') YEAR
!      READ(CLDATE,'(4X,I2)') MONTH
!      READ(CLDATE,'(6X,I2)') DAY
!      READ(CLDATE,'(8X,I2)') HOUR
!      ANMINS =

      DO JO=1,I_NB_MESS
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

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSYNOP
        ZLAT = ZLATA(JO)             !Z_DONNEES(18,JO)
        ZLON = ZLONA(JO)             !Z_DONNEES(19,JO)
!        IF ( I_CQ_BDM(18,JO).EQ.2 .OR. I_CQ_BDM(19,JO).EQ.2 )           &
!     &    CYCLE OBS_BCLE
        IF (ZLAT.EQ.999999..OR.ZLON.EQ.999999.) GOTO 100
!     &   ) GOTO 100 !CYCLE OBS_BCLE
        IOCH    = 0
        ITYPSTA = 3
        IZERO   = 0
!        IF (Z_DONNEES(12,JO).NE.RABSI) ITYPSTA = NINT(Z_DONNEES(12,JO))

        IF (ITYPSTAA(JO).NE.999999) ITYPSTA = ITYPSTAA(JO)

        CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPSTA,IZERO,IZERO,IZERO,        &
     &                    IZERO,IZERO,IZERO,ZLAT,IOCH)
        IITY = MOD( IOCH , 1000 )
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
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

!        IF ( Z_DONNEES(20,JO).NE.RABSI ) ZALT = Z_DONNEES(20,JO)

         IF (ZALTA(JO).NE.999999.) ZALT = ZALTA(JO)

!        IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(18,JO))
!        IF ( I_CQ_BDM(19,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(19,JO))
!        IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(20,JO))
!        IF ( I_CQ_BDM(13,JO).NE.NABSI .AND. I_CQ_BDM(14,JO).NE.NABSI    &
!     &       .AND. I_CQ_BDM(15,JO).NE.NABSI )                           &
!     &    ICQDAT = MAX0( INCQ(I_CQ_BDM(13,JO)) ,                        &
!     &             MAX0( INCQ(I_CQ_BDM(14,JO)) ,                        &
!     &                   INCQ(I_CQ_BDM(15,JO)) ) )
!        IF ( I_CQ_BDM(16,JO).NE.NABSI .AND. I_CQ_BDM(17,JO).NE.NABSI )  &
!     &    ICQETM = MAX0(INCQ(I_CQ_BDM(16,JO)),INCQ(I_CQ_BDM(17,JO)))

        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +    &
     &         ICQLAT
        IRFL =1111

!        IF ( Z_DONNEES(7,JO).NE.RABSI )                                 &
!     &    ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

        ZPSTA = RABSO
        ZPMER = RABSO
        ICQCV = 3

!        IF ( Z_DONNEES(24,JO).NE.RABSI .AND. I_CQ_BDM(24,JO).NE.2 )

         IF ( ZPMERA(JO).NE.999999.) ZPMER = ZPMERA(JO)   !Z_DONNEES(24,JO)

!        IF ( Z_DONNEES(21,JO).NE.RABSI .AND.                            &
!     &       I_CQ_BDM(21,JO).NE.2             ) THEN

        IF (ZPSTAA(JO).NE.999999.) THEN
          ZPSTA =ZPSTAA(JO)*100              !Z_DONNEES(21,JO)
!          IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQCV = I_CQ_BDM(21,JO)
        ELSE
          ZPSTA = 999999.
        ENDIF

        IPRESCD = 5
        IF ( ZPSTA.NE.RABSO ) THEN
          IPRESCD = 1
        ELSE IF ( ZPMER.NE.RABSO ) THEN
          IPRESCD = 0
        ELSE IF ( ZPRE(JO).NE.999999. ) THEN
!          IF ( NINT(Z_DONNEES(22,JO)).EQ.85000. ) THEN
           IF ( ZPRE(JO).EQ.85000. ) THEN
            IPRESCD = 2
          ELSE IF ( ZPRE(JO).EQ.70000. ) THEN
                 !( NINT(Z_DONNEES(22,JO)).EQ.70000. ) THEN
            IPRESCD = 3
          ELSE IF ( ZPRE(JO).EQ.90000. ) THEN
                 !( NINT(Z_DONNEES(22,JO)).EQ.90000. ) THEN
            IPRESCD = 9
          ELSE IF ( ZPRE(JO).EQ.100000. ) THEN
                 !( NINT(Z_DONNEES(22,JO)).EQ.100000. ) THEN
            IPRESCD = 10
          ELSE IF ( ZPRE(JO).EQ.50000. ) THEN
                 !( NINT(Z_DONNEES(22,JO)).EQ.50000. ) THEN
            IPRESCD = 11
          ELSE IF ( ZPRE(JO).EQ.92500. ) THEN
                 !( NINT(Z_DONNEES(22,JO)).EQ.92500. ) THEN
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
!     bit    13     coordonnee verticale en metres

        INBP = 0

!  geopotentiel

        IF ( ( ZPMER.NE.RABSO.AND.ZALT.NE.999999..AND.ZALT.LT.ZALTSY )  &
     &  .OR. ( (IITY.EQ.NSHSCD.OR.IITY.EQ.NATSHS).AND.ZPMER.NE.RABSO )  &
     &    ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(3)
          ZPOB(INBP) = - ZPMER*100
          ZVAR(INBP) = 0.
          ICQPA      = 3
!          IF ( I_CQ_BDM(24,JO).NE.NABSI )  ICQPA = I_CQ_BDM(24,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
           IFLG(INBP) = 2064
!        ELSE IF ( ZALT.NE.999999..AND.ZPSTA.NE.999999. ) THEN
!          INBP = INBP + 1
!          IVNM(INBP) = NVNUMB(3)
!          ZPOB(INBP) = ZPSTA
!          ZVAR(INBP) = ZALT * RG
!          ICQPA      = 3
!          IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQPA = I_CQ_BDM(20,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
!          IFLG(INBP) = 2064
!        ELSE IF ( ZALT.NE.RABSO .AND. I_CQ_BDM(20,JO).NE.2 .AND.        &
!     &            Z_DONNEES(22,JO).NE.RABSI .AND.                       &
!     &            Z_DONNEES(23,JO).NE.RABSI .AND.                       &
!     &            I_CQ_BDM(22,JO).NE.2      .AND.                       &
!     &            I_CQ_BDM(23,JO).NE.2             ) THEN
!          INBP = INBP + 1
!          IVNM(INBP) = NVNUMB(3)
!          ZPOB(INBP) = Z_DONNEES(22,JO)
!          ZVAR(INBP) = Z_DONNEES(23,JO)
!          ICQCVB     = 3
!          ICQPA      = 3
!          IF ( I_CQ_BDM(22,JO).NE.NABSI ) ICQCVB = I_CQ_BDM(22,JO)
!          IF ( I_CQ_BDM(23,JO).NE.NABSI ) ICQPA  = I_CQ_BDM(23,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)

        ENDIF

!  temperature a 2m

        IF ( ZT2M(JO).NE.999999 .AND. (ZPSTA .NE. 999999.               &
     &  .OR. ZPMER .NE. 999999.)) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(10)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = ZT2M(JO)+273.16       !Z_DONNEES(29,JO)
!------------------------------------------
!          ZVAR(INBP) = ZT2M(JO)
!------------------------------------------
          ICQPA      = 3
!          IF ( I_CQ_BDM(29,JO).NE.NABSI ) ICQPA = I_CQ_BDM(29,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
           IFLG(INBP) = 2048
        ENDIF

!  humidite relative a 2m via la temperature du point de rosee a 2m
!  ajout de l'humidite specifique

        ZT  = RABSI
        ZTD = RABSI

!        IF ( Z_DONNEES(29,JO).NE.RABSI .AND.                            &
!     &       Z_DONNEES(30,JO).NE.RABSI .AND.                            &
!     &       I_CQ_BDM(29,JO).NE.2      .AND.                            &
!     &       I_CQ_BDM(30,JO).NE.2      .AND.                            &
!     &           Z_DONNEES(30,JO).LE.Z_DONNEES(29,JO) ) THEN
         IF ( ZT2M(JO).NE.999999..AND.ZDEW2M(JO).NE.999999.             &
     &        .AND. (ZPSTA .NE. 999999.                                 &
     &  .OR. ZPMER .NE. 999999.)) THEN
          ZT   = ZT2M(JO)  + 273.16           !Z_DONNEES(29,JO)
          ZTD  = ZDEW2M(JO)+ 273.16           !Z_DONNEES(30,JO)
!---------------------------------------
!          ZT   = ZT2M(JO)
!          ZTD  = ZDEW2M(JO)
!---------------------------------------
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(7)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = NINT( 100. * ( EW(ZTD) / EW(ZT) ) )
          ZHU        = ZVAR(INBP) / 100.
          ICQPA      = 3
!          IF ( I_CQ_BDM(30,JO).NE.NABSI ) ICQPA = I_CQ_BDM(30,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
           IFLG(INBP) = 2048
           IF ( LRH2Q .AND. ZPSTA.NE.RABSO .AND.                        &
     &          ZPSTA .NE. 999999. ) THEN
            ZDELTA = MAX( 0. , SIGN(1.,RTT-ZT) )
            ZES    = FOEW(ZT,ZDELTA)
            ZESOP  = ZES / ZPSTA
            ZQS    = FOQS(ZESOP)
            ZQ     = FOQS(ZHU*ZESOP)
            ZHUEE  = 0.10
            ZQEEFH = ZQS * ZHUEE
!           ZTEE   = ...
!           ZQEEFT = FODQS(ZQS,ZESOP,FODLEW(ZT,ZDELTA))
!           ZQEEFT = ZQEEFT * ZHU * ZTEE
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(63)
            ZPRL(INBP) = ZQEEFH
            ZPOB(INBP) = ZPSTA
            ZVAR(INBP) = ZQ
            IFLG(INBP) = IFLG(INBP-1)
          ENDIF
        ENDIF

!  direction et force du vent

!        IF ( Z_DONNEES(27,JO).NE.RABSI .AND.                            &
!     &       Z_DONNEES(28,JO).NE.RABSI .AND.                            &
!     &       Z_DONNEES(27,JO).NE.400.  .AND.                            &
!     &       I_CQ_BDM(27,JO).NE.2      .AND.                            &
!     &       I_CQ_BDM(28,JO).NE.2             ) THEN
         IF ( ZDIR(JO).NE.999999..AND.ZWSP(JO).NE.999999.               &
     &        .AND.    (ZPSTA .NE. 999999.                              &
     &  .OR. ZPMER .NE. 999999.)) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(56)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = ZWSP(JO)            !Z_DONNEES(28,JO)
          ZVAR(INBP) = ZDIR(JO)            !Z_DONNEES(27,JO)
          ICQPA      = 3
!          IF ( I_CQ_BDM(27,JO).NE.NABSI ) ICQPA = I_CQ_BDM(27,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
           IFLG(INBP) = 2048
        ENDIF

!  nebulosite totale

!        IF ( Z_DONNEES(36,JO).NE.RABSI .AND.                            &
!     &       I_CQ_BDM(36,JO).NE.2             ) THEN

         IF ( ZNEB(JO).NE.999999..AND.ZNEB(JO).LE.100                   &
     &      .AND.ZNEB(JO).GE.0. .AND.    (ZPSTA .NE. 999999.            &
     &  .OR. ZPMER .NE. 999999.)) THEN

          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(45)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = ZNEB(JO)        !Z_DONNEES(36,JO)
          ICQPA      = 3
!          IF ( I_CQ_BDM(36,JO).NE.NABSI ) ICQPA = I_CQ_BDM(36,JO)
          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
          IFLG(INBP) = 2048
        ENDIF

!  temperature de surface de la mer

!        IF ( Z_DONNEES(52,JO).NE.RABSI .AND.                            &
!     &       I_CQ_BDM(52,JO).NE.2             ) THEN
!          INBP = INBP + 1
!          IVNM(INBP) = NVNUMB(12)
!          ZPOB(INBP) = ZPSTA
!          ZVAR(INBP) = Z_DONNEES(52,JO)
!          ICQPA      = 3
!          IF ( I_CQ_BDM(52,JO).NE.NABSI ) ICQPA = I_CQ_BDM(52,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
!        ENDIF

!  hauteur de la couche de neige

!        IF ( Z_DONNEES(78,JO).NE.RABSI ) THEN
         IF ( ZSNOW(JO).LE.200000. ) THEN
!     &  .AND. (ZPSTA .LT. 200000..AND. ZPMER .LT. 200000.)) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(46)
          ZPOB(INBP) = ZPSTA
!          ZVAR(INBP) = Z_DONNEES(78,JO)
          ZVAR(INBP) = ZSNOW(JO)
          ICQPA      = 3
!          IF ( I_CQ_BDM(78,JO).NE.NABSI ) ICQPA = I_CQ_BDM(78,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
          IFLG(INBP) = 2048
!          WRITE(*,66) JO, CINDIC(JO), ZLAT, ZLON, ZVAR(INBP)
!66        FORMAT(' Snow OBS:',I6,' ',A5,2F9.3,F8.3)
        ENDIF

!  precipitations

        ITTTT = 6
        IF ( ITTTT.NE.6 ) THEN
        IF ( Z_DONNEES(48,JO).NE.RABSI .AND.                            &
     &       I_CQ_BDM(48,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 6. * 3600.
          ZVAR(INBP) = Z_DONNEES(48,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(48,JO).NE.NABSI ) ICQPA = I_CQ_BDM(48,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(47,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(47,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 3. * 3600.
          ZVAR(INBP) = Z_DONNEES(47,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(47,JO).NE.NABSI ) ICQPA = I_CQ_BDM(47,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(49,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(49,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 12. * 3600.
          ZVAR(INBP) = Z_DONNEES(49,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(49,JO).NE.NABSI ) ICQPA = I_CQ_BDM(49,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(50,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(50,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 24. * 3600.
          ZVAR(INBP) = Z_DONNEES(50,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(50,JO).NE.NABSI ) ICQPA = I_CQ_BDM(50,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(42,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(42,JO).NE.2      .AND.                       &
     &            Z_DONNEES(43,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(43,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = Z_DONNEES(42,JO) * 3600.
          ZVAR(INBP) = Z_DONNEES(43,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(43,JO).NE.NABSI ) ICQPA = I_CQ_BDM(43,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(44,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(44,JO).NE.2      .AND.                       &
     &            Z_DONNEES(45,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(45,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = Z_DONNEES(44,JO) * 3600.
          ZVAR(INBP) = Z_DONNEES(45,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(45,JO).NE.NABSI ) ICQPA = I_CQ_BDM(45,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(46,JO).NE.RABSI .AND.                       &
     &            I_CQ_BDM(46,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 3600.
          ZVAR(INBP) = Z_DONNEES(46,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(46,JO).NE.NABSI ) ICQPA = I_CQ_BDM(46,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

        END IF

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC
          WRITE (NULOBI,*) IDAT,IETM,ZALT,INLV,IRFL,ISTD
          DO J=1,INBP
            WRITE (NULOBI,*) IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),IFLG(J)
          END DO
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + INBP
        ENDIF

 100  ENDDO !OBS_BCLE

!-----------------------------------------------------------------------

      RETURN
      END
