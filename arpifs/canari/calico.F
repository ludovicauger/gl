      SUBROUTINE CALICO
!--------------------------------------------------------------------
!  DK CALICO : Initialisation des ecart-types d'erreur d'observation
!  ---------   et des ecart-types d'erreur de representativite

!  auteur        :  Ph. Caille  04/90
!  modifications :  Ph. Caille  05/93  passage du FOC au CMAFOC
!                   Ph. Caille  03/96  passage du CMAFOC au CMAFOC
!                   JN  Thepaut 10/97  retrait du test NCONF.EQ.131 pour 
!                                      les SATEM
!--------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE QAPASS   , ONLY : JPNVS
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE QAETEO   , ONLY : ECTERO   ,ETEOST
      USE QAREF    , ONLY : REF_STAT
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOTP   ,NCMOCH   ,
     &            NCMNLV   ,NCDTBP   ,NCDTOC   ,NINSTBP  ,NINSTOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMFOE   ,
     &            NCMOER   ,NCMRER   ,NCMPER
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,
     &            NABSCD   ,NSHRED   ,NATSHS   ,NSYRCD   ,NAIREP   ,
     &            NSATOB   ,NTEMP    ,NPILOT   ,NSATEM
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!  But : initialisation  des ecart-types d'erreur d'observation et
!  ---   des ecart-types d'erreur de representativite dans le
!        tableau ROBSAR, pour chaque "wagon"
!  Sequence d'appel     : CALL CALICO
!  ----------------
!  Sous-programme amont : CAMELO
!  --------------------
!  COMMON utilises      : YOMDIMO  - YOMOBA   - QAETEO
!  ---------------        YOMCMHDR - YOMCMBDY - YOMVNMB - YOMOCTP
!  Algorithme :
!  ----------
!    - initialisations
!    - pour chaque observation
!       - recherche du sous-type d'observations
!       - pour chaque parametre de l'observation
!          - recherche de l'indice du parametre concerne
!          - recherche des niveaux pression correspondants
!          - saisie de l'ecart-type d'erreur d'observation
!          - saisie de l'ecart-type d'erreur de representativite
!--------------------------------------------------------------------
#endif


      REAL      ZOUAVE(JPNVS-1), ZLOGP(JPNVS)

#include "fcobs.h"
!--------------------------------------------------------------------
      DO JO = 1 , JPNVS
        ZLOGP(JO) = LOG( REF_STAT(JO,1) )
      ENDDO
      DO JO = 1 , JPNVS-1
        ZOUAVE(JO) =  1. / ( ZLOGP(JO) - ZLOGP(JO+1) )
      ENDDO
!--------------------------------------------------------------------
!  - 1 -  Pour chaque observation traitee
!         -------------------------------


      DO JO = 1 , NOBTOT
        IADO   = MOBPNT(JO)
        IOBTYP = INTREA(ROBSAR(IADO+NCMOTP))
        IOCH   = INTREA( ROBSAR(IADO+NCMOCH) )
        ICDT   = IBITS(IOCH,NCDTBP,NCDTOC)
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))

!--------------------------------------------------------------------
!  - 2 -  Recherche du sous-type d'observation
!         ------------------------------------


        IOSTYP = 1
        IF ( IOBTYP.EQ.NSYNOP ) THEN
          IF ( ICDT.EQ.NSRSCD .OR. ICDT.EQ.NATSCD .OR.
     &     ICDT.EQ.NSYRCD                          ) THEN
            IOSTYP = 1
          ELSEIF ( ICDT.EQ.NSHSCD .OR. ICDT.EQ.NABSCD .OR.
     &     ICDT.EQ.NSHRED .OR. ICDT.EQ.NATSHS      ) THEN
            IOSTYP = 2
          ELSE
            IOSTYP = 2
          ENDIF
        ELSEIF ( IOBTYP.EQ.NSATOB ) THEN
          ITPSB = IBITS(IOCH,NINSTBP,NINSTOC)
          IF ( ITPSB.EQ.60 ) THEN
            IOSTYP = 2
          ELSEIF ( ITPSB.EQ.62 ) THEN
            IOSTYP = 1
          ELSEIF ( ITPSB.EQ.63 ) THEN
            IOSTYP = 4
          ELSEIF ( ITPSB.EQ.68 ) THEN
            IOSTYP = 3
          ELSE 
            IOSTYP = 5
          ENDIF
        ENDIF

!--------------------------------------------------------------------
!  - 3 -  Pour chaque parametre (wagon) de l'observation
!         ----------------------------------------------


        INBWAG = INTREA(ROBSAR(IADO+NCMNLV))

        DO J1 = 1 , INBWAG
          INIVO  = 0
          ZPRESS = 1.
          IADW   = IADO + ICMHLN + (J1-1)*ICMBLN

!  - 3.1 -  recherche de l'indice correspondant au parametre traite

          INOVAR = INTREA(ROBSAR(IADW+NCMVNM))
          IF ( INOVAR.EQ.NVNUMB( 3) ) THEN
            IOPARO = 1
          ELSEIF ( INOVAR.EQ.NVNUMB( 8) .OR.
     &              INOVAR.EQ.NVNUMB(10)      ) THEN
            IOPARO = 2
          ELSEIF ( INOVAR.EQ.NVNUMB(12) ) THEN
            IOPARO = 5
          ELSEIF ( INOVAR.EQ.NVNUMB( 1) .OR.
     &              INOVAR.EQ.NVNUMB( 2) .OR.
     &              INOVAR.EQ.NVNUMB(56) .OR.
     &              INOVAR.EQ.NVNUMB(57)      ) THEN
            IOPARO = 3
          ELSEIF ( INOVAR.EQ.NVNUMB( 5) .OR.
     &              INOVAR.EQ.NVNUMB( 7) .OR.
     &              INOVAR.EQ.NVNUMB(34) .OR.
     &              INOVAR.EQ.NVNUMB(46) .OR.
     &              INOVAR.EQ.NVNUMB(58) ) THEN
            IOPARO = 4
          ELSEIF ( INOVAR.EQ.NVNUMB(4) ) THEN
            IOPARO = 5
          ELSE
            GOTO 340
          ENDIF

!  - 3.2 -  recherche des indices niveaux pression idoines

          IF ( IOBTYP.EQ.NAIREP .OR. IOBTYP.EQ.NSATOB .OR.
     &         IOBTYP.EQ.NTEMP  .OR. IOBTYP.EQ.NPILOT      ) THEN
            ZPRESS = ROBSAR(IADW+NCMPPP)
            INIVO  = 0

            DO JA = JPNVS-1 , 1 , -1
              IF ( ZPRESS.GT.REF_STAT(JA+1,1) ) INIVO = JA
            ENDDO

          ENDIF

!  - 3.3 -  saisie de l'ecart-type d'erreur d'observation

          IF ( IOBTYP.EQ.NSATEM ) THEN
            PRESB  = ROBSAR(IADW+NCMPRL)
            PRESH  = ROBSAR(IADW+NCMPPP)
            INDCOU = 0
            ZEPS   = 1.E-5

            DO JB = 1 , JPNVS-1
              DO JH = JB+1 , JPNVS
                INDCOU = INDCOU + 1
                ZECT = REF_STAT(JB,1) - REF_STAT(JB+1,1) - ZEPS

                IF ( ABS(PRESB-REF_STAT(JB,1)).LT.ZECT .AND.
     &           ABS(PRESH-REF_STAT(JH,1)).LT.ZEPS ) THEN
                  ROBSAR(IADW+NCMOER) = ETEOST(INDCOU)
                  GOTO 333
                ENDIF

              ENDDO
            ENDDO

! Pb sur les bornes de la couche
            ROBSAR(IADW+NCMOER) = 9999.99
            WRITE (NULOUT,*) ' SATEM bizarre  P bas ',PRESB,
     &       '   P haut ',PRESH

 333        CONTINUE

            PRESH  = ROBSAR(IADW+NCMPPP)
            IF ( ABS(PRESH-70000.) .LT. 1.E-5 ) THEN
              ROBSAR(IADW+NCMOER) = ETEOST(7)
            ELSEIF ( ABS(PRESH-50000.) .LT. 1.E-5 ) THEN
              ROBSAR(IADW+NCMOER) = ETEOST(6)
            ELSEIF ( ABS(PRESH-30000.) .LT. 1.E-5 ) THEN
              ROBSAR(IADW+NCMOER) = ETEOST(5)
            ELSEIF ( ABS(PRESH-10000.) .LT. 1.E-5 ) THEN
              ROBSAR(IADW+NCMOER) = ETEOST(4)
            ELSEIF ( ABS(PRESH- 5000.) .LT. 1.E-5 ) THEN
              ROBSAR(IADW+NCMOER) = ETEOST(3)
            ELSEIF ( ABS(PRESH- 3000.) .LT. 1.E-5 ) THEN
              ROBSAR(IADW+NCMOER) = ETEOST(2)
            ELSEIF ( ABS(PRESH- 1000.) .LT. 1.E-5 ) THEN
              ROBSAR(IADW+NCMOER) = ETEOST(1)
            ELSE
              WRITE (NULOUT,*) ' SATEM bizarre  P bas ',
     &         ROBSAR(IADW+NCMPRL),' P haut ', PRESH
            ENDIF

          ELSEIF ( IOBTYP.EQ.NAIREP .OR. IOBTYP.EQ.NSATOB .OR.
     &              IOBTYP.EQ.NTEMP  .OR. IOBTYP.EQ.NPILOT ) THEN

            IF ( INIVO .EQ. 0 ) THEN
              ROBSAR(IADW+NCMOER)=ECTERO(IOBTYP,IOSTYP,IOPARO,JPNVS)
            ELSE
              ROBSAR(IADW+NCMOER)=ZOUAVE(INIVO) *
     &         ( (ZLOGP(INIVO)-LOG(ZPRESS))
     &         * ECTERO(IOBTYP,IOSTYP,IOPARO,INIVO+1)
     &         + (LOG(ZPRESS)-ZLOGP(INIVO+1))
     &         * ECTERO(IOBTYP,IOSTYP,IOPARO,INIVO) )
            ENDIF

          ELSE
            ROBSAR(IADW+NCMOER)=ECTERO(IOBTYP,IOSTYP,IOPARO,1)
          ENDIF

!  - 3.4 -  saisie des ecarts-type d'erreur de representativite
!           et de persistance

 340      CONTINUE

          ROBSAR(IADW+NCMRER) = 0.
          ROBSAR(IADW+NCMPER) = 0.

!  - 3.5 -  saisie de l'ecart-type d'erreur d'obs. finale

          ROBSAR(IADW+NCMFOE) = ROBSAR(IADW+NCMOER)

!  - 3.6 -  fin de la boucle sur les wagons, puis sur les obs.

        ENDDO

      ENDDO

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALICO
