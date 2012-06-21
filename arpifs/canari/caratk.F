      SUBROUTINE CARATK
!-------------------------------------------------------------------------
!  DK CARATK : Initialisation de variables specifiques au controle
!  ---------   de la qualite des observations
!  auteur        : Ph. Caille  02/92
!  modifications : Ph. Caille  03/96
!-------------------------------------------------------------------------
!  But : initialisations des  parametres de recherche geographique,
!  ---   des differents types  de predicteurs et  predictands  pour
!        chaque type d'observations, etc...
!        la liste des parametres initialises est presentee dans les
!        commentaires du comdeck QADORE

!  Sequence d'appel     : CALL CARATK
!  ----------------
!  Arguments d'entree   :
!  ------------------
!  Arguments de sortie  : tout se passe dans le COMMON QADORE
!  -------------------
!  Sous-programme amont : CAVODK
!  --------------------
!  Sous-programmes aval :
!  --------------------
!  COMMON utilises      : PARDIMO - QAPAVU - QADORE - YOMLUN
!  ---------------        
!-------------------------------------------------------------------------


      USE PARDIMO  , ONLY : JPNOTP
      USE QAPAVU   , ONLY : JPNVX    ,JPNVY
      USE YOMLUN   , ONLY : NULOUT
      USE QADORE   , ONLY : MINM     ,NMXGSL   ,NMXGQ    ,QDISTR   ,
     &            QDISTV



!  distance de recherche autour d'un point (en metres)

      REAL      , DIMENSION( JPNOTP * JPNOTP ) ::  ZDISTR=(/ 
     &               250000.,       0.,       0.,  250000.,  500000.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,  250000.,  250000.,       0.,  500000.,
     &               500000.,       0.,       0.,       0.,       0.,
     &                    0.,  250000.,  250000.,       0.,  500000.,
     &               500000.,       0.,       0.,       0.,       0.,
     &               250000.,       0.,       0.,  250000.,  250000.,
     &                    0.,       0.,       0.,       0.,       0.,
     &               250000.,  250000.,  250000.,  250000.,  500000.,
     &               500000.,       0.,       0.,       0.,       0.,
     &                    0.,  250000.,  250000.,       0.,  500000.,
     &               500000.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,  800000.,
     &                    0.,  750000.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0./)

!  distance verticale maximale de recherche autour d'un niveau (en hPa) si byniv
!  Actuellement, ZDISTV est fixe a 100 hPa de facon arbitraire car byvert !

      REAL      , DIMENSION( JPNOTP * JPNOTP ) ::  ZDISTV=(/ 
     &                10000.,       0.,       0.,   10000.,   10000.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,   10000.,   10000.,       0.,   10000.,
     &                10000.,       0.,       0.,       0.,       0.,
     &                    0.,   10000.,   10000.,       0.,   10000.,
     &                10000.,       0.,       0.,       0.,       0.,
     &                10000.,       0.,       0.,   10000.,   10000.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                10000.,   10000.,   10000.,   10000.,   10000.,
     &                10000.,   10000.,       0.,       0.,       0.,
     &                    0.,   10000.,   10000.,       0.,   10000.,
     &                10000.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,   10000.,
     &                    0.,   10000.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0.,
     &                    0.,       0.,       0.,       0.,       0. /)

!             -------------------
!              N B .   D ' O B S
!             -------------------
!  nombre maximum d'observations de chaque type a selectionner dans
!  la premiere phase de recherche geographique

      INTEGER   , DIMENSION( JPNOTP * JPNOTP ) ::  IMXGSL=(/
     &     700,    0,    0,  100,  200,    0,    0,    0,    0,    0 ,
     &       0, 1000,  500,    0,  200,  100,    0,    0,    0,    0 ,
     &       0, 1000,  500,    0,  200,  100,    0,    0,    0,    0 ,
     &     700,    0,    0,  100,  200,    0,    0,    0,    0,    0 ,
     &     700, 1000,  500,  100,  200,  100,    0,    0,    0,    0 ,
     &       0, 1000,  500,    0,  200,  100,    0,    0,    0,    0 ,
     &       0,    0,    0,    0,  200,    0,  500,    0,    0,    0 ,
     &       0,    0,    0,    0,    0,    0,    0,    0,    0,    0 ,
     &       0,    0,    0,    0,    0,    0,    0,    0,    0,    0 ,
     &       0,    0,    0,    0,    0,    0,    0,    0,    0,    0 /)

!  nombre maximum d'observations de chaque type a selectionner dans
!  chaque secteur de recherche autour d'un point

      INTEGER   , DIMENSION( JPNOTP * JPNOTP ) ::  IMXGQ=(/
     &              4,  0,  0,  4,  4,  0,  0,  0,  0,  0 ,
     &              0,  4,  4,  0,  4,  4,  0,  0,  0,  0 ,
     &              0,  4,  4,  0,  4,  4,  0,  0,  0,  0 ,
     &              4,  0,  0,  4,  4,  0,  0,  0,  0,  0 ,
     &              4,  4,  4,  4,  4,  4,  0,  0,  0,  0 ,
     &              0,  4,  4,  0,  4,  4,  0,  0,  0,  0 ,
     &              0,  0,  0,  0,  4,  0,  4,  0,  0,  0 ,
     &              0,  0,  0,  0,  0,  0,  0,  0,  0,  0 ,
     &              0,  0,  0,  0,  0,  0,  0,  0,  0,  0 ,
     &              0,  0,  0,  0,  0,  0,  0,  0,  0,  0 /)

!             -----------------------
!              P R E D I C T A N D S
!             -----------------------
!  nombre de types de predictands retenus par type d'obs.

      INTEGER   , DIMENSION( JPNVX * JPNOTP ) ::  IINM=(/ 
     &           10, 0, 0,10,10, 0, 0, 0, 0, 0,                         phi
     &           20, 0, 0,20,20, 0, 0, 0, 0, 0,                         T
     &            6, 6, 6, 6, 6, 6, 0, 0, 0, 0,                         U
     &            6, 6, 6, 6, 6, 6, 0, 0, 0, 0,                         V
     &            0, 0, 0, 0, 0, 0,20, 0, 0, 0,                         E
     &           20, 0, 0, 0,20, 0,20, 0, 0, 0,                         HU
     &           20, 0, 0,20, 0, 0, 0, 0, 0, 0,                         SST
     &           20, 0, 0, 0, 0, 0, 0, 0, 0, 0 / )                      SN   


!-------------------------------------------------------------------------
!  - 1 -  Test de coherence entre les data et jpnotp, jpnvx et jpnvy
!         ----------------------------------------------------------


      IF ( JPNOTP.NE.10 .OR. JPNVX.NE.8 .OR. JPNVY.NE.8 ) THEN
        WRITE (NULOUT,101) JPNOTP,JPNVX,JPNVY
        CALL ABOR1(' CARATK / jpnotp - jpnvx - jpnvy ')
      ENDIF

 101  FORMAT(' *** probleme PARAMETER dans CARATK *** ',/,
     &       ' on attend JPNOTP = 10 et JPNOTP vaut ',I2,/,
     &       ' on attend JPNVX  = 8  et JPNVX  vaut ',I2,/,
     &       ' on attend JPNVY  = 8  et JPNVY  vaut ',I2)

!-------------------------------------------------------------------------
!  - 2 -  Initialisation du common qadore
!         -------------------------------


      DO J2 = 1 , JPNOTP
        DO J1 = 1 , JPNVX
          MINM(J1,J2) = IINM(J1*J2)
        ENDDO
      ENDDO

      DO J2 = 1 , JPNOTP
        DO J1 = 1 , JPNOTP
          NMXGSL(J1,J2) = IMXGSL(J1*J2)
          NMXGQ (J1,J2) = IMXGQ (J1*J2)
          QDISTR(J1,J2) = ZDISTR(J1*J2)
          QDISTV(J1,J2) = LOG(ZDISTV(J1*J2)+1.)
        ENDDO
      ENDDO

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CARATK
