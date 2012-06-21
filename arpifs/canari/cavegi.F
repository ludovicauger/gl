      SUBROUTINE CAVEGI
!****-------------------------------------------------------------------
!****  DK CAVEGI : initialisation de QACVEG
!****     ------   (controle de l'analyse de surface associee a ISBA)
!****
!****   Auteur :       D. Giard    03/94  05/96
!****      Mod :       E. Bazile   01/97 Retrait du biais moyen de T2m/Hu2m
!****                                    pour analyse de l'eau du sol
!****                  D. Giard    06/97 Differents rappels clim.
!****-------------------------------------------------------------------
!**   ROUTINES APPELANTES: - CANAMI -  APPEL: CALL CAVEGI
!**   ENTREES: - EXPLICITE - NAMELIST NACVEG
!**   SORTIES: - *QACVEG* : constantes et cles de controle de l'analyse de
!**               surface associee a ISBA, utilisees dans CACSTS si LSOLV=.T.
!**   COMMONS: - YOMLUN  : UNITES LOGIQUES
!**            - YOMPHY1 : CONSTANTES PHYSIQUES
!**            - QACTEX  : CLEFS DE L'ANALYSE - RAPPEL CLIM
!**            - YOMDAG  : DESCRIPTION DE L'EBAUCHE
!**   EXTERNES: - ABOR1  - ROUTINE SYSTEME D'ARRET D'EXECUTION.
!****-------------------------------------------------------------------

      USE YOMCT0   , ONLY : LELAM
      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDLSM
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMPHY   , ONLY : LSOLV
      USE YOMPHY1  , ONLY : EWFC     ,EWWILT   ,GWFC     ,GWWILT
      USE YOMDAG   , ONLY : NECHGU   ,NTYPGU
      USE QACTEX   , ONLY : RCLIMCA
      USE QACVEG   , ONLY : CINCW    ,RINCW    ,RBIAT    ,RBIAH    ,
     &            VGAT1    ,VGAT2    ,VGAT3    ,VGAH1    ,VGAH2    ,
     &            VGAH3    ,VGBT1    ,VGBT2    ,VGBT3    ,VGBH1    ,
     &            VGBH2    ,VGBH3    ,VGCT1    ,VGCT2    ,VGCH1    ,
     &            VGCH2    ,SIGT2MP  ,SIGHP1   ,SIGHP2   ,SIGT2MR  ,
     &            SIGH2MR  ,ADWR     ,NLISSEW  ,LSGOBS   ,LIMVEG   ,
     &            MINDJ    ,V10MX    ,SPRECIP  ,SWFC     ,LHUMID   ,
     &            LISSEW   ,SIGT2MO  ,SIGH2MO  ,ANEBUL   ,NNEBUL   ,
     &            SNEIGT   ,NNEIGT   ,SNEIGW   ,NNEIGW   ,SCOEFT   ,
     &            SCOEFH   ,RCLIMTS  ,RCLIMTP  ,RCLIMWS  ,RCLIMWP  ,
     &            RCLIMN   ,RCLIMV

      IMPLICIT LOGICAL (L)

#include "nacveg.h"

!**---------------------------------------------------------------------
!**  0. Analyse de surface sans ISBA : initialisation minimale.
!**     -------------------------------------------------------
!**
      RCLIMTS = 1.
      RCLIMTP = 1.
      RCLIMWS = 1.
      RCLIMWP = 1.
      RCLIMN = 10.
      RCLIMV =  5.
      LISSEW = .FALSE.
      IF (.NOT. LSOLV) RETURN

!**---------------------------------------------------------------------
!**  1. Initialisation des polynomes bruts et des champs de reference.
!**     --------------------------------------------------------------
!**
! lecture des coefficients polynomiaux
      DO J=1,24
        READ(61,'(6X,8F10.4)') VGAT1(J),VGAT2(J),VGAT3(J),
     &   VGBT1(J),VGBT2(J),VGBT3(J),
     &   VGCT1(J),VGCT2(J)
      ENDDO
      DO J=1,24
        READ(61,'(6X,8F10.4)') VGAH1(J),VGAH2(J),VGAH3(J),
     &   VGBH1(J),VGBH2(J),VGBH3(J),
     &   VGCH1(J),VGCH2(J)
      ENDDO

! constantes pour le limon (reference)
      ZSAB = 43.
      ZARG = 18.
      ADWR = GWFC*(ZARG**EWFC) - GWWILT*(ZARG**EWWILT)

! ecarts-type d'erreur de prevision
      SIGHP1= 15.E-2
      DO J = 1,24
        SIGT2MP(J)= MAX(.3 , 2.7*(1.-((REAL(J)-15.)/9.)**2))
        SIGHP2(J)= (REAL(J)*2./3. - 15.)*1.E-2
      ENDDO

! ecarts-type d'erreur d'observation de reference
      SIGT2MR = 1.
      SIGH2MR = 10.E-2

!**---------------------------------------------------------------------
!**  2. Lecture et controle de la namelist NACVEG.
!**     ------------------------------------------
!**
! valeurs par defaut
      LIMVEG  = .FALSE.
      MINDJ   = 0
      V10MX   = 20.
      SPRECIP = 1.
      SWFC    = 1.
      LHUMID  = .FALSE.
      SIGT2MO = 1.
      SIGH2MO = 10.E-2
      ANEBUL  = 0.
      NNEBUL  = 1
      SNEIGT  = 0.
      NNEIGT  = 1
      SNEIGW  = 0.
      SCOEFT  = 0.
      SCOEFH  = 0.

! lecture
      CALL POSNAM(NULNAM,'NACVEG')
      READ (NULNAM,NACVEG, ERR=30, END=40)

! controles
      V10MX  = ABS(V10MX)
      SPRECIP= MAX(SPRECIP,0.)
      SWFC   = MAX(SWFC,1.)
      ANEBUL = MAX(0.,MIN(1.,ANEBUL))
      NNEBUL = ABS(NNEBUL)
      SNEIGT = MAX(0.,MIN(1.,SNEIGT))
      NNEIGT = ABS(NNEIGT)
      SNEIGW = MAX(0.,MIN(1.,SNEIGW))
      NNEIGW = ABS(NNEIGW)
      SCOEFT = MAX(0.,MIN(1.,SCOEFT))
      SCOEFH = MAX(0.,MIN(1.,SCOEFH))
      RCLIMN = MAX(0.,RCLIMN)
      RCLIMV = MAX(0.,RCLIMV)
      IF (RCLIMCA.GT.0.) THEN
        RCLIMTS= MAX(0.,MIN(1./RCLIMCA,RCLIMTS))
        RCLIMTP= MAX(0.,MIN(1./RCLIMCA,RCLIMTP))
        RCLIMWS= MAX(0.,MIN(1./RCLIMCA,RCLIMWS))
        RCLIMWP= MAX(0.,MIN(1./RCLIMCA,RCLIMWP))
      ENDIF

!**---------------------------------------------------------------------
!**  3. Initialisation des variables internes.
!**     --------------------------------------
!**
      ZEPS   = 1.E-13
      LSGOBS = SIGT2MO.GT.0. .AND. SIGH2MO.GT.0. .AND.
     & (ABS(SIGH2MO-SIGH2MR).GT.ZEPS .OR. ABS(SIGT2MO-SIGT2MR).GT.ZEPS)
      NLISSEW= 0
      CINCW(1)= 'PROFINC.RESERV.1'
      CINCW(2)= 'PROFINC.RESERV.2'
      CINCW(3)= 'PROFINC.RESERV.3'

      IF (LISSEW) THEN
        ALLOCATE(RBIAT(0:NDLSM,NDGSA:NDGEN))
        ALLOCATE(RBIAH(0:NDLSM,NDGSA:NDGEN))
        DO JGL=NDGSA,NDGEN
          DO JLON=0,NDLSM
            RBIAT(JLON,JGL) = 0.
            RBIAH(JLON,JGL) = 0.
          ENDDO
        ENDDO
        ALLOCATE(RINCW(0:NDLSM,NDGSA:NDGEN,3))
        DO J=1,3
          DO JGL=NDGSA,NDGEN
            DO JLON=0,NDLSM
              RINCW(JLON,JGL,J) = 0.
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!**---------------------------------------------------------------------
!**  4. Controle de l'ebauche.
!**     ----------------------
!**
      IF (.NOT.LELAM) THEN
        IF (NTYPGU.NE.3) CALL ABOR1(' TYPE DE GUESS INCORRECT') 
        IF (NECHGU.NE.6) THEN
          WRITE (NULOUT,10)
          V10MX = 0.
        ENDIF
      ENDIF
 10   FORMAT(/,
     & ' ATTENTION : L ANALYSE ISBA DE L HUMIDITE DU SOL, ADAPTEE A',
     & ' DES PREVISIONS 6h, EST INVALIDEE -SEUIL SUR LE VENT- !')

!**----------------------------------------------------------------------
!**  5. Impressions.
!**     ------------
!**
      WRITE (NULOUT,20) 
     &  LIMVEG, V10MX, MINDJ, SPRECIP, SWFC,
     &  LHUMID, LISSEW, LSGOBS, SIGT2MO, SIGH2MO,
     &  ANEBUL, NNEBUL, SNEIGT, NNEIGT, SNEIGW, NNEIGW,
     &  SCOEFT, SCOEFH,
     &  RCLIMTS, RCLIMTP, RCLIMWS, RCLIMWP, RCLIMN, RCLIMV
 20   FORMAT(/,
     & '     NAMELIST NACVEG (ANALYSE DE SURFACE ISBA)',/,
     & '     -----------------------------------------',/,
     & ' CONDITIONS D ANALYSE DU CONTENU EN EAU DU SOL :',/,1X,  
     & ' LIMVEG :',L2,' V10MX :',F7.2, ' MINDJ :',I3,
     & ' SPRECIP :',F7.2,' SWFC :',F7.3,/,
     & ' PONDERATION DES INCREMENTS :',/,1X,
     & ' LHUMID :',L2,' LISSEW :',L2,
     & ' LSGOBS :',L2,' SIGT2MO :',F5.2,' SIGH2MO :',F4.2,/,1X,
     & ' ANEBUL :',F4.2,' NNEBUL :',I2,
     & ' SNEIGT :',F4.2,' NNEIGT :',I2,
     & ' SNEIGW :',F4.2,' NNEIGW :',I2,/,
     & ' CALCUL DU BIAIS :',/,1X,
     & ' SCOEFT :',F4.2,' SCOEFH :',F4.2,/,
     & ' RAPPEL VERS LA CLIM. :',/,1X,
     & ' RCLIMTS :',F5.2,' RCLIMTP :',F5.2,
     & ' RCLIMWS :',F5.2,' RCLIMWP :',F5.2,
     & ' RCLIMN :',F5.2,' RCLIMV :',F5.2)

!**---------------------------------------------------------------------
      RETURN
 30   CONTINUE
      CALL ABOR1 (' ROUTINE *CAVEGI*: ERREUR LECTURE ')
 40   CONTINUE
      CALL ABOR1 (' ROUTINE *CAVEGI*: FIN DE FICHIER SUR *NULNAM* ')

!**---------------------------------------------------------------------
      END SUBROUTINE CAVEGI
