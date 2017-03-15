      SUBROUTINE EXT_LAM_AIREP(KNBMESS,KNBMECR,CDTYPM,KNBWAG,           &
     &                     PLATN,PLATS,PLONO,PLONE,KPLEIN,input)
!-----------------------------------------------------------------------

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"
! #include "oulan_nadirs.h"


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
!=========================================================
      character*5  input
      character*10 CLDATE
      INTEGER      NUM(KNBMESS),IDATE(KNBMESS,6)
      INTEGER      IDO1(KNBMESS),IDO2(KNBMESS)
      INTEGER      IPHASE(KNBMESS),ISYST(KNBMESS)
      INTEGER      errStatus
      CHARACTER*6  TID(KNBMESS)
      REAL         RLAT(KNBMESS),RLON(KNBMESS),RALT(KNBMESS),           &
     &             RTEMP(KNBMESS),                                      &
     &             RWDIR(KNBMESS),RSPEED(KNBMESS)
!=========================================================

#include "oulan_yombitu.h"

      EW(T) = EXP( 60.22274788372                                    -  &
     &             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -  &
     &             ( 6822.400210096 -                                   &
     &               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -  &
     &             ALOG(T)*( 5.139266694451 -                           &
     &               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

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

      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS

      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE

      DO J2=1,KNBMESS
        NUM(J2)   = NABSI
        IPHASE(J2)= NABSI
        RLAT(J2)  = RABSI
        RLON(J2)  = RABSI
        RALT(J2)  = RABSI
        RTEMP(J2) = RABSI
        RWDIR(J2) = RABSI
        RSPEED(J2)= RABSI
      ENDDO

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '


!161   FORMAT(I6,3x,A6,3x,I8,I4,7(1x,F10.2))
!      OPEN(30,file='amdar_ascii.dat',STATUS='OLD',IOSTAT=errStatus)
!      if(errStatus.ne.0) then
!       WRITE(NULOUT,*) ' '
!       WRITE(NULOUT,*) ' AMDAR AMDAR AMDAR AMDAR '
!       write(NULOUT,*) ' PROBLEM: NO AMDAR FILE !!!!!!'
!       write(NULOUT,*) ' FILE: amdar_ascii.dat NOT FOUND!!!'
!      WRITE(*,*)'ext_lam_airep Problem cannot find amdar_ascii.dat file'
!       WRITE(NULOUT,*) ' '
!       RETURN
!      end if
!      I_NB_MESS = 0
!      DO IO=1,KNBMESS
!       READ(30,161,END=999) NUM(IO),TID(IO),IDO1(IO),IDO2(IO),RLAT(IO), &
!     &              RLON(IO),IPHASE(IO),RALT(IO),                       &
!     &              RTEMP(IO),RWDIR(IO),RSPEED(IO)
!       I_NB_MESS = I_NB_MESS + 1
!       write(*,*) NUM(IO),TID(IO),IDO1(IO),IDO2(IO),RLAT(IO),RLON(IO),  &
!     &             IPHASE(IO),RALT(IO),                                 &
!     &              RTEMP(IO),RWDIR(IO),RSPEED(IO)
!
!      END DO
!999   CONTINUE

      WRITE(CLDATE,'(I8.8,I2.2)') NDATE,NRESO

      CALL EXT_AIREP_BUFR(KNBMESS,RLAT,RLON,TID,IPHASE,ISYST,           &
     &               RTEMP,RWDIR,RSPEED,RALT,I_NB_MESS,IDATE,           &
     &               INPUT,I_CODE_RETOUR_EXT,CLDATE,                    &
     &               PLATN,PLATS,PLONO,PLONE)


      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

         IF ( I_CODE_RETOUR_EXT.NE.0 ) THEN

            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,        &
     &             ' I_CODE_RETOUR_EXT = ',I2,/)
            RETURN
         ENDIF

      write(*,*) 'Nombre total d observation extraites = ',I_NB_MESS

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      DO JO=1,I_NB_MESS

         IF ( RALT(JO).EQ.RABSI .OR.                                    &
     &        RALT(JO) .EQ. 0                 ) CYCLE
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
        CLINDIC = " '        ' "
        CLLAT   = '            '
        CLLON   = '            '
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

        IOTP = NAIREP
        ZLAT = RLAT(JO)
        ZLON = RLON(JO)
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH    = 0
        IZERO   = 0
        IPHVOL  = 7

 !        IF( IPHASE(JO) .EQ. 1) THEN
 !           IPHVOL  = 5
 !       ELSEIF( IPHASE(JO) .EQ. 2) THEN
 !          IPHVOL  = 6
 !       ELSE
 !          IPHVOL  = 3
 !       END IF

         IF ( IPHASE(JO) .GE. 3 .AND. IPHASE(JO) .LE. 7)                &
     &        IPHVOL  = IPHASE(JO)

        IF ( input .eq. 'airep' .or. input .eq. 'amdar' .or.            &
     &       input .eq. 'eamda' .or. input .eq. 'modes' ) then
           ISYSNAV = 7
           IPOCV   = 13   ! AIREP/AMDAR : METERS
         IF ( ISYST(JO) .EQ. 0 .OR.                                     &
     &        ISYST(JO) .EQ. 1 .OR.                                     &
     &        ISYST(JO) .EQ. 7)                                         &
     &        ISYSNAV = ISYST(JO)
        ELSE IF ( input .eq. 'acars' )  then
           ISYSNAV = 15
           IPOCV   = 12   ! ACARS: PASCAL
         IF ( ISYST(JO) .GE. 0 .AND. ISYST(JO) .LE. 15 )                &
     &        ISYSNAV = ISYST(JO)
        ELSE
           ISYSNAV = 7
           IPOCV   = 13
           WRITE(*,*) '        WARNING     '
           WRITE(*,*) 'INPUT FILE UNKNOWN!!!!!!!'
        END IF


        CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,ISYSNAV,IPHVOL,IZERO,       &
     &                    IZERO,IZERO,IZERO,ZLAT,IOCH)

!        IDAT = IDO1(JO)
!        IETM = IDO2(JO)*100

         IDAT = IDATE(JO,1)*10000 + IDATE(JO,2)*100  + IDATE(JO,3)
         IETM = IDATE(JO,4)*10000 + IDATE(JO,5)*100  + IDATE(JO,6)

         CLINDIC(3:8) = TID(JO)

        ZALT = RALT(JO)

        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +    &
     &         ICQLAT


!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres

        ZPRESS = RALT(JO)
        ICQCV  = 3

        INBP   = 0

!  temperature
!        IF(RTEMP(JO).NE.-999999.AND.ZPRESS.NE.-999999) THEN
        IF(INT(RTEMP(JO)).NE.NABSO.AND.INT(ZPRESS).NE.NABSO) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(8)
          ZPOB(INBP) = ZPRESS
          ZVAR(INBP) = RTEMP(JO) + 273.16
          ICQPA      = 3
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,IPOCV)
        END IF

!  humidite relative via la temperature du point de rosee

        ZT  = RABSI
        ZTD = RABSI

!        IF ( Z_DONNEES(17,JO).NE.RABSI .AND.                            &
!     &       Z_DONNEES(18,JO).NE.RABSI .AND.                            &
!     &       I_CQ_BDM(17,JO).NE.2       .AND.                           &
!     &       I_CQ_BDM(18,JO).NE.2       .AND.                           &
!     &       Z_DONNEES(18,JO).LE.Z_DONNEES(17,JO) ) THEN
!          ZT   = Z_DONNEES(17,JO)
!          ZTD  = Z_DONNEES(18,JO)
!          INBP = INBP + 1
!          IVNM(INBP) = NVNUMB(5)
!          ZPOB(INBP) = ZPRESS
!          ZVAR(INBP) = NINT( 100. * ( EW( ZTD ) / EW( ZT ) ) )
!          ICQPA      = 3
!          IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPA = I_CQ_BDM(18,JO)
!          IFLG(INBP) = 0
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
!          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,IPOCV)
!        ENDIF

!  direction et force du vent

!        IF(RSPEED(JO).NE.-999999.AND.RWDIR(JO).NE.-999999) THEN
        IF(INT(RSPEED(JO)).NE.NABSO.AND.INT(RWDIR(JO)).NE.NABSO) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(1)
          ZPOB(INBP) = ZPRESS
          ZPRL(INBP) = RSPEED(JO)
          ZVAR(INBP) = RWDIR(JO)
          ICQPA      = 3
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,IPOCV)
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
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO

!-----------------------------------------------------------------------

      RETURN
      END
