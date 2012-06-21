      SUBROUTINE OULAN_QUIKSCAT_TO_OBSOUL
     &  (KNBMESS,KNBMECR,CDTYPM,KNBWAG,KPLEIN)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"


      PARAMETER ( JP_NBX_PAR = 10 )

      CHARACTER CL_BRUT*8, CLLAT*12, CLLON*12
      CHARACTER CDTYPM*10, CL_NULL*5, CLDATSET*14
      CHARACTER CLINDIC*12, CLSATOUT(10)*3, CLNBSATOUT(10)*6
      INTEGER   INOSAT(30), INBSAT(30), INBSATOUT(10)

      INTEGER   IVNM(JP_NBX_PAR), IFLG(JP_NBX_PAR)
      INTEGER   I_NB_SET, I_NB_MESS, I_NB_WIND
      REAL      ZPOB(JP_NBX_PAR), ZPRL(JP_NBX_PAR), ZVAR(JP_NBX_PAR)

! declarations en provenance du CEPMMT
! ------------------------------------

      INTEGER            :: j, nskip
      LOGICAL            :: ok

! QUIKSCAT MGDR Data Storage Arrays (50km)
! NumberWindVectorCells, NumberBeams, Maximumwinds

      INTEGER, PARAMETER :: NWVC    = 38
      INTEGER, PARAMETER :: NB      = 4
      INTEGER, PARAMETER :: NMXWIND = 4

      INTEGER            :: Rev_Number, WVC_Row, Satellite_ID,
     &                      Instrument_ID, GMF_ID, Software_ID

      INTEGER, PARAMETER :: ms0=4

      CHARACTER *24      :: WVC_Row_Time

      REAL               :: Cross_Track_Res,
     &                      Along_Track_Res

! Counters, local variables
! n (counter) number of input BUFR messages read

      INTEGER            :: n, JWVC, jw
      LOGICAL            :: leof
      INTEGER            :: year, month, days, day
      INTEGER            :: hour, minute, seconde

      REAL, PARAMETER    :: Z_MISSV = -777.77

! Dummy variables for some arguments of read_qscat25kmbufr
! that are not used in this program

      INTEGER, PARAMETER :: JBUFL=20000
      INTEGER               KBUFL, KBUFF(JBUFL)

      REAL, DIMENSION(NWVC) ::  WVC_Lat, WVC_Lon,
     &                          Model_Speed, Model_Dir,
     &                          MP_bias

      REAL, DIMENSION(ms0,NB,NWVC) ::
     &              Sigma0_Lat, Sigma0_Lon,
     &              Sigma0_Azimuth, Sigma0_Incidence,
     &              Sigma0, Kp_Alpha, Kp_Beta,
     &              Kp_Gamma, Sigma0_Atten_Value

      REAL, DIMENSION(NMXWIND,NWVC) ::
     &              Wind_Speed, Wind_Dir,
     &              Wind_Speed_Err,  Wind_Dir_Err,
     &              Max_Likelihood_Est

      REAL   , DIMENSION(ms0,NWVC) ::  MP_Rain_Index
      INTEGER, DIMENSION(ms0,NWVC) ::  NOF_Rain_Index
      REAL   , DIMENSION(ms0,NWVC) ::  Rn

      INTEGER, DIMENSION(NWVC) ::
     &              WVC_Quality_Flag, WVC_Selection,
     &              WVC_Col, Num_Ambigs,
     &              Sigma0_In_Cell, Num_Fore_Inner,
     &              Num_Fore_Outer, Num_Aft_Inner,
     &              Num_Aft_Outer

      INTEGER, DIMENSION(ms0,NB,NWVC) ::
     &              Sigma0_Surface_Flag,
     &              Sigma0_Qual_Flag,
     &              Sigma0_Mode_Flag,
     &              K_Polar

#include "oulan_yombitu.h"

!-----------------------------------------------------------------------

      INOSAT           = 0
      INBSAT           = 0
      CLNBSATOUT       = '      '
      CLSATOUT         = '   '
      INBSATOUT        = 0
      I_NB_SAT_OUT     = 0
      IZERO            = 0
      ICQUN            = 1
      INUMST           = 0
      INBEXTOT         = 0
      INBRETOT         = 0
      INBPRECIP        = 0
      CL_BRUT          = 'BRUTUS'//CHAR(0)
      I_NB_SET         = KNBMESS / NWVC
      I_NB_MESS        = 0
      Z_EPSILON_M      = -1.E-10
      Z_EPSILON_P      = +1.E-10

      nskip            = 0
      Cross_Track_Res  = 50000.
      Along_Track_Res  = 50000.
      leof             = .false.

      KNBMECR          = 0
      KPLEIN           = 0

!-----------------------------------------------------------------------

!  Traitement sur la fauchee
!  -------------------------

      BOUCLE_PAQUET : DO JSET=1,I_NB_SET+nskip
!     ----------------------------------------

        CALL OULAN_READ_BUFR_QUIKSCAT
     i        ( CL_BRUT, JSET, nskip, I_NB_SET,
     o        WVC_Row_Time, Rev_Number, WVC_Row,
     o        WVC_Lat, WVC_Lon, WVC_Quality_Flag,
     o        Model_Speed, Model_Dir, Num_Ambigs,
     o        Wind_Speed, Wind_Dir, Wind_Speed_Err, Wind_Dir_Err,
     o        Max_Likelihood_Est, WVC_Selection,
     o        Sigma0_In_Cell, Sigma0_Lat, Sigma0_Lon,
     o        Sigma0_Azimuth, Sigma0_Incidence,
     o        Sigma0, Kp_Alpha, Kp_Beta, Kp_Gamma,
     o        Sigma0_Atten_Value, Sigma0_Qual_Flag,
     o        Sigma0_Mode_Flag, Sigma0_Surface_Flag,
     o        MP_Rain_Index, NOF_Rain_Index, MP_bias, Rn,
     o        Satellite_ID, Instrument_ID,
     o        Cross_Track_Res, Along_Track_Res,
     o        WVC_Col, GMF_ID, Software_ID,
     o        Num_Fore_Inner, Num_Fore_Outer,
     o        Num_Aft_Inner, Num_Aft_Outer,
     o        K_Polar, 
     o        KBUFL, KBUFF, leof )

        IF ( leof ) RETURN
        IF ( JSET <= nskip ) CYCLE BOUCLE_PAQUET

        I_NB_MESS = I_NB_MESS + NWVC
        IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS

!-----------------------------------------------------------------------

!  Traitements sur 1 set de donnees qui contient NWVC points de mesure (lat. et lon.)
!  ----------------------------------------------------------------------------------

        INBEXTOT = INBEXTOT + NWVC

!  WARNING  temporarily passing WVC_Row_Time instead of WVC_Row_Time_50km.
!           subroutine ave_WVC_Row_Time has not been written yet.

        IOTP     = NABSO
        IOCH     = NABSO
        IDAT     = NABSO
        IETM     = NABSO
        ZALT     = RABSO
        IRFL     = 11111
        ISTD     = 0
        CLINDIC  = 12H '        '

!  parametres de la loco. identiques quelles que soient les cellules
!  -----------------------------------------------------------------

        READ (WVC_Row_Time,'(I4,1X,I3,1X,I2,1X,I2,1X,I2,1X,I3)')
     &    year, days, hour, minute, seconde
        CALL OULAN_QUANTIEME_TO_MOISJOUR(year,days,month,day)
        IF ( day == 0 .and. month == 1) CYCLE BOUCLE_PAQUET

        IDAT = year*10000 + month*100  + day
        IETM = hour*10000 + minute*100 + seconde
        WRITE (CLDATSET( 1: 8),'(I8)')   IDAT
        WRITE (CLDATSET( 9:14),'(I6.6)') IETM !format pour tout remplir

        IF ( LCUTOFF .AND. CLDATSET.GT.CDATFIN(4) ) CYCLE BOUCLE_PAQUET

        IOTP = NSCATT
        CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,IZERO,IOCH)

        IF ( Satellite_ID /= INT(Z_MISSV) ) THEN
          IINDIC = Satellite_ID
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          ILPREND = 0
          DO JSAT=1,MNBSATSEL(N_QUIKSCAT)
            IF ( IINDIC.EQ.MNOSATSEL(N_QUIKSCAT,JSAT) ) ILPREND = 1
          ENDDO
          IF ( ILPREND.EQ.0 ) THEN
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
            CYCLE BOUCLE_PAQUET
          ENDIF
          ILENVE = 0
          DO JNST=1,INUMST
            IF ( IINDIC.EQ.INOSAT(JNST) ) ILENVE = JNST
          ENDDO
          IF ( ILENVE.EQ.0 ) THEN
            INUMST = INUMST + 1
            ILENVE = INUMST
            INOSAT(INUMST) = IINDIC
            INBSAT(INUMST) = 1
          ELSE
            INBSAT(ILENVE) = INBSAT(ILENVE) + 1
          ENDIF
        ELSE
          CYCLE BOUCLE_PAQUET
        ENDIF

!  boucle sur les cellules
!  -----------------------

        BOUCLE_MESSAGE : DO JWVC=1,NWVC
!       -------------------------------

!  Saisie de la locomotive

          IRLN     = NABSO
          ZLAT     = RABSO
          ZLON     = RABSO
          CLLAT    = 12H
          CLLON    = 12H
          INLV     = NABSO

          IF ( WVC_Lat(JWVC)          == Z_MISSV      .OR.
     &         WVC_Lon(JWVC)          == Z_MISSV      .OR.
     &         WVC_Quality_Flag(JWVC) == int(Z_MISSV) .OR.
     &         WVC_Col(JWVC)          == int(Z_MISSV) .OR.
     &         Num_Ambigs(JWVC)       == int(Z_MISSV)       ) 
     &      CYCLE BOUCLE_MESSAGE

          ZLAT = WVC_Lat(JWVC)
          ZLON = WVC_Lon(JWVC)
          IF ( ZLAT.LT. -90. .OR. ZLAT.GT. 90. ) CYCLE BOUCLE_MESSAGE
          IF ( ZLON.LT.-180. .OR. ZLON.GT.180. ) CYCLE BOUCLE_MESSAGE
          WRITE (CLLAT(2:11),'(F10.5)') ZLAT
          WRITE (CLLON(2:11),'(F10.5)') ZLON

!  Saisie des wagons (parametres)

          DO JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
          ENDDO

          I_NB_WIND  = 0

!  informations auxiliaires

! info 1  numero de la cellule -> ZVAR
!         code qualite du vent -> IFLG

          IVNM(1) = NVNUMB(59)
          ZVAR(1) = WVC_Col(JWVC)
          IFLG(1) = WVC_Quality_Flag(JWVC)

          INBP  = 1

          I_FLG = 0
          ICQCV = 3
          ICQPA = 3
          I_FLG = KBITEC(I_FLG,ICQCV, 1)
          I_FLG = KBITEC(I_FLG,ICQPA, 3)

          BOUCLE_VENTS : DO JW=1,NMXWIND
            IF ( Wind_Speed(JW,JWVC)         == Z_MISSV  .OR.
     &           Wind_Dir(JW,JWVC)           == Z_MISSV  .OR.
     &           Max_Likelihood_Est(JW,JWVC) == Z_MISSV       ) THEN
              CYCLE BOUCLE_VENTS
            ELSE
              I_NB_WIND  = I_NB_WIND + 1
              ZFF        = Wind_Speed(JW,JWVC)
              ZDD        = Wind_Dir(JW,JWVC)
              ZU         = - ZFF * SIN(ZDD*RDERAD)
              ZV         = - ZFF * COS(ZDD*RDERAD)
              INBP       = INBP + 1
              IVNM(INBP) = NVNUMB(62)
!              IVNM(INBP) = NVNUMB(48)
              ZPOB(INBP) = Max_Likelihood_Est(JW,JWVC)
              ZPRL(INBP) = Num_Ambigs(JWVC)
              ZVAR(INBP) = ZU
!              ZVAR(INBP) = Wind_Dir(JW,JWVC)
              IFLG(INBP) = I_FLG
              INBP       = INBP + 1
              IVNM(INBP) = NVNUMB(61)
!              IVNM(INBP) = NVNUMB(49)
              ZPOB(INBP) = Max_Likelihood_Est(JW,JWVC)
              ZPRL(INBP) = Num_Ambigs(JWVC)
              ZVAR(INBP) = ZV
!              ZVAR(INBP) = Wind_Speed(JW,JWVC)
              IFLG(INBP) = I_FLG
            ENDIF
          ENDDO BOUCLE_VENTS

          INLV = INBP
          IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

          IF ( INBP.GT.1 .AND. I_NB_WIND == Num_Ambigs(JWVC) ) THEN
            INBRETOT = INBRETOT + 1
            WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                       IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                       (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                       IFLG(J),J=1,INBP)
            KNBMECR = KNBMECR + 1
            KNBWAG  = KNBWAG + INBP
            IF ( L_GEOPOINTS ) 
     &        WRITE (NULGEO,'(F11.5,F11.5,I5)') ZLON,ZLAT,IINDIC
          ENDIF

        ENDDO BOUCLE_MESSAGE

      ENDDO BOUCLE_PAQUET

!-----------------------------------------------------------------------

      WRITE (NULOUT,101) INBEXTOT,INBRETOT
      DO JNST=1,INUMST
        WRITE (NULOUT,102) INOSAT(JNST),INBSAT(JNST)
      ENDDO
      WRITE (NULOUT,103)
      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,104) CLSATOUT,CLNBSATOUT

 101  FORMAT(/,'     Extraction des donnees QUIKSCAT',/,5X,31('-'),//,
     &  ' Nombre messages extraits ',20X,': ',I6,/,' Nombre messages',
     &  ' retenus ',21X,': ',I6,/)
 102  FORMAT(' Satellite :  ',I3,3X,I6,' messages')
 103  FORMAT(/)
 104  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))

!-----------------------------------------------------------------------

      RETURN
      END
