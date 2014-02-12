      SUBROUTINE EXT_LAM_PILOT(KNBMESS,KNBMECR,CDTYPM,KNBWAG,           &
     &      PLATN,PLATS,PLONO,PLONE,KPLEIN,input)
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

      PARAMETER ( JP_NBX_PAR = 10000  )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_AUTORISATION  * 30
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(1200,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(1200,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

!============================================================
         character(len=*)  input

         INTEGER idate(JP_NBX_PAR,6)
!         INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
!         REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
         REAL       ZALTA(JP_NBX_PAR),                                  &
     &              ZLATA(JP_NBX_PAR),                                  &
     &              ZLONA(JP_NBX_PAR)
         INTEGER    INDIC(JP_NBX_PAR),INBNIVA(JP_NBX_PAR),              &
     &              ITYPSTA(JP_NBX_PAR)
         INTEGER    IPRES(JP_NBX_PAR,100),IGEO(JP_NBX_PAR,100),         &
     &              ITEMP(JP_NBX_PAR,100),IDEW(JP_NBX_PAR,100),         &
     &              IDIR(JP_NBX_PAR,100),IWSP(JP_NBX_PAR,100),          &
     &              ISGN(JP_NBX_PAR,100)

        CHARACTER*10 CLDATE

!============================================================


      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
      INTEGER iii,jjj

#include "oulan_yombitu.h"

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      IZERO   = 0
      ICQUN   = 1

      ICUTOFF = 1
      IF ( CDTYPM.NE.'PILOT     ' ) ICUTOFF = 2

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

      CL_DONNEES          = ' '
      Z_DONNEES           = RABSI
      I_CQ_BDM            = NABSI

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


!---------------------- FORMAT -----------------------------
! WE USE ONLY BUFR FORMAT !!!!!!
!---- BUFR
         WRITE(CLDATE,'(I8.8,I2.2)') NDATE,NRESO

           CALL EXT_PILOT_BUFR(ZALTA,ZLATA,ZLONA,INDIC,INBNIVA,         &
     &       IPRES,IGEO,ITEMP,IDEW,IDIR,IWSP,ISGN,idate,                &
     &       ITYPSTA,I_NB_MESS,I_CODE_RETOUR_EXT,                       &
     &       input,CLDATE,PLATN,PLATS,PLONO,PLONE)
!-------------------------------------------------------------

!      do iii=1,I_NB_MESS
!
!        write(37,*) '-----------  obs:',iii
!        write(37,*) ZALTA(iii),ZLATA(iii),ZLONA(iii),INDIC(iii)
!        write(37,*) itypsta(iii),inbniva(iii)
!
!        do jjj=1,inbniva(iii)
!           write(37,*) '++',jjj,IPRES(iii,jjj),IGEO(iii,jjj),           &
!    &               ITEMP(iii,jjj)
!           write(37,*) '++',jjj,IDEW(iii,jjj),IDIR(iii,jjj),            &
!    &               IWSP(iii,jjj),ISGN(iii,jjj)
!       end do
!
!      end do





      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      write(*,*) 'Nombre total d observation extraites = ',I_NB_MESS

         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.                              &
     &        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,        &
     &             ' I_CODE_RETOUR_EXT = ',I2,/)
            RETURN
         ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      OBS_BCLE: DO JO=1,I_NB_MESS
!        IF ( LCUTOFF .AND.                                              &
!     &       CL_DONNEES(ICUTOFF,JO)(1:14).GT.CDATFIN(4) )               &
!     &    CYCLE OBS_BCLE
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

        IOTP = NPILOT
        ZLAT = ZLATA(JO)      !Z_DONNEES(19,JO)
        ZLON = ZLONA(JO)      !Z_DONNEES(20,JO)
!        IF ( I_CQ_BDM(19,JO).EQ.2 .OR. I_CQ_BDM(20,JO).EQ.2 )           &
!     &    CYCLE OBS_BCLE
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH    = 0
        ITYPMES = 15

!--- This is the Radiosonde type (BUFR table 02011):
!    by the way we skip for now -- default EEC type

!        IF (Z_DONNEES(12,JO).NE.RABSI) ITYPMES = NINT(Z_DONNEES(12,JO))

        CALL OULAN_CAROBS_new(IOTP,CDTYPM,ITYPMES,IZERO,IZERO,ZLAT,IOCH)

        IDAT = IDATE(JO,1)* 10000  +                                    &!NINT( Z_DONNEES(14,JO) ) * 10000  +
     &         IDATE(JO,2)* 100    +                                    &!NINT( Z_DONNEES(15,JO) ) * 100    +
     &         IDATE(JO,3)             !NINT( Z_DONNEES(16,JO) )
        IETM = IDATE(JO,4)* 10000  +                                    &!NINT( Z_DONNEES(17,JO) ) * 10000  +
     &         IDATE(JO,5)* 100    +                                    &!NINT( Z_DONNEES(18,JO) ) * 100
     &         IDATE(JO,6)
!
!        IF ( Z_DONNEES(3,JO).EQ.RABSI ) THEN
!          IINDIC = NINT( Z_DONNEES(1,JO) ) * 1000  +                    &
!     &             NINT( Z_DONNEES(2,JO) )

!--- If PILOT land we take the WMO BLOCK + WMO STATION
!    If PILOTSHIP we should take the string...
!    by the way PILOTSHIPs do not exist ;-)

          WRITE (CLINDIC(3:7),'(I5.5)') INDIC(JO)     !IINDIC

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
!        ZALT = Z_DONNEES(21,JO)

         IF (INT(ZALTA(JO)).NE.NABSO) ZALT = ZALTA(JO)

!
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
!
!        IF ( Z_DONNEES(7,JO).NE.RABSI )                                 &
!     &    ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

!--- Amendement=BIAS (BDM), No availability in BUFR reports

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
!     bit    11     information sur niveau manquante
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres
!     bits 14 et 15 = 0 si partie A
!                   = 1 si partie B
!                   = 2 si partie C
!                   = 3 si partie D

        INBNIV = INBNIVA(JO)        !INT( Z_DONNEES(22,JO) )
        IF ( INBNIV.EQ.0 .OR. INBNIV.EQ.NABSI ) CYCLE OBS_BCLE

        INBP = 0

        PAR_BCLE: DO JN=1,INBNIV
          ID    = 22 + (JN-1)*5
          ICQCV = 3
          ICQPA = 3
          IPART = 0

!--- Following French OBSOUL: we prefer Pressure levels,
!                          otherwise height levels
!                          ICQCV is neglected (flagstable, pre-processing)

!          IF ( Z_DONNEES(ID+1,JO).NE.RABSI .AND.                        &
!     &         I_CQ_BDM(ID+1,JO).NE.2            ) THEN
!            ZPNIV  = Z_DONNEES(ID+1,JO)
!            IPOCV  = 12
!            ZLIM   = 10000.
!            ZPTEST = ZPNIV
!            IF ( I_CQ_BDM(ID+1,JO).NE.NABSI ) ICQCV = I_CQ_BDM(ID+1,JO)

!            WRITE(50,*) JO,JN,IPRES(JO,JN),IGEO(JO,JN)

            IF ( IPRES(JO,JN) .NE. NABSO ) THEN
               ZPNIV = FLOAT(IPRES(JO,JN))
               IPOCV  = 12
               ZLIM   = 10000.
               ZPTEST = ZPNIV

!          ELSE IF ( Z_DONNEES(ID+3,JO).NE.RABSI .AND.                   &
!     &              I_CQ_BDM(ID+3,JO).NE.2            ) THEN

            ELSE IF ( IGEO(JO,JN) .NE. NABSO ) THEN
               ZPNIV = IGEO(JO,JN)/100.
               IPOCV  = 13
               ZLIM   = - 16179.7
               ZPTEST = - ZPNIV

!!!            ZPNIV  = FLOAT(IPRES(JO,JN))    !Z_DONNEES(ID+3,JO)
!!!            IPOCV  = 13
!!!            ZLIM   = - 16179.7
!!!            ZPTEST = - ZPNIV
!            IF ( I_CQ_BDM(ID+3,JO).NE.NABSI ) ICQCV = I_CQ_BDM(ID+3,JO)
           ELSE
             CYCLE PAR_BCLE
           ENDIF

!OV: ICQNV is uninitialized below, assume 0 (???)
           ICQNV = 0
!          ICQNV = INT(Z_DONNEES(ID+2,JO))
!          INSTD = KBITLU(ICQNV,6,1)
!          ISURF = KBITLU(ICQNV,7,1)
!          IF ( ZPTEST.GE.ZLIM ) THEN
!            IF ( INSTD.EQ.1 ) THEN
!              IPART = 0
!            ELSE
!              IPART = 1
!            ENDIF
!          ELSE
!            IF ( INSTD.EQ.1 ) THEN
!              IPART = 2
!            ELSE
!              IPART = 3
!            ENDIF
!          ENDIF
          IF ( ZPNIV.GE. ZLIM ) THEN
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

!  direction et force du vent

!          IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.                        &
!     &         Z_DONNEES(ID+5,JO).NE.RABSI .AND.                        &
!     &         Z_DONNEES(ID+4,JO).NE.400.   .AND.                       &
!     &         I_CQ_BDM(ID+4,JO).NE.2       .AND.                       &
!     &         I_CQ_BDM(ID+5,JO).NE.2             ) THEN

           IF( IDIR(JO,JN).NE.999999.AND.                               &
     &             IWSP(JO,JN).NE.999999) THEN


            INBP = INBP + 1
            IF ( ISGN(JO,JN) .EQ.0 ) THEN !IF ( ISURF.EQ.1 ) THEN
              IVNM(INBP) = NVNUMB(56)
            ELSE
              IVNM(INBP) = NVNUMB(1)
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZPRL(INBP) = IWSP(JO,JN)/100.     !Z_DONNEES(ID+5,JO)
            ZVAR(INBP) = IDIR(JO,JN)/100.     !Z_DONNEES(ID+4,JO)
!            IF ( I_CQ_BDM(ID+4,JO).NE.NABSI ) ICQPA = I_CQ_BDM(ID+4,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQNV, 5)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,IPOCV)
            IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF
!
        ENDDO PAR_BCLE
!
        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC
          WRITE (NULOBI,*) IDAT,IETM,ZALT,INLV,IRFL,ISTD
          DO J=1,INBP
            WRITE (NULOBI,*) IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),           &
     &                     IFLG(J)
          END DO
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1

          IF ( L_GEOPOINTS ) THEN
            ITPM = MOD( IOCH , 1000 )
            WRITE (NULGEO,'(F11.5,F11.5,I5)') ZLON,ZLAT,ITPM
          ENDIF
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

      RETURN
      END
