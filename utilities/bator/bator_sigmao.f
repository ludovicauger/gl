      SUBROUTINE BATOR_SIGMAO(POBS,KDIM,KNBOBS,KADRO)

!-------------------------------------------------------------------

!  - 0 -  Declaration et initialisations des variables
!         --------------------------------------------

      IMPLICIT LOGICAL(L)

#include "bator_pardimo.h"
#include "bator_yomlwp.h"
#include "bator_yomtomv.h"
#include "bator_yomcsts.h"
#include "bator_yomsigo.h"

      INTEGER   KADRO(KNBOBS)
      REAL      POBS(KDIM)

      INTEGER   INVTPM(JPNXBDM),INVVNM(JPNXBDM),ICDOTP(JPNOTP)
      INTEGER   ICDSB(0:128)
      REAL      ZOUAVE(JPNVS-1),ZLOGP(JPNVS)

#include "bator_yombitu.h"

      INVTPM = 1
      INVVNM = 0
      ICDOTP = 0
      ICDSB  = 1

      INVTPM(NSRSCD) = 1
      INVTPM(NATSCD) = 1
      INVTPM(NSHSCD) = 2
      INVTPM(NABSCD) = 2
      INVTPM(NSHRED) = 2
      INVTPM(NATSHS) = 2
      INVTPM(NSYNOR) = 1
      INVTPM(NRADOH) = 1
      INVTPM(NSTBCD) = 0
      INVTPM(NSTB86) = 0
      INVTPM(NPABCD) = 1
      INVTPM(NTYPHO) = 2

      ICDOTP(NSATOB) = 1

      ICDSB(60) = 2
      ICDSB(62) = 1
      ICDSB(63) = 4
      ICDSB(68) = 3
      ICDSB(69) = 5

      INVVNM(NVNUMB( 3)) = 1
      INVVNM(NVNUMB( 8)) = 2
      INVVNM(NVNUMB(10)) = 2
      INVVNM(NVNUMB( 1)) = 3
      INVVNM(NVNUMB( 2)) = 3
      INVVNM(NVNUMB(56)) = 3
      INVVNM(NVNUMB(57)) = 3
      INVVNM(NVNUMB( 5)) = 4
      INVVNM(NVNUMB( 7)) = 4
      INVVNM(NVNUMB(34)) = 4
      INVVNM(NVNUMB(46)) = 4
      INVVNM(NVNUMB(58)) = 4
      INVVNM(NVNUMB( 4)) = 5
      INVVNM(NVNUMB(12)) = 5
      INVVNM(NVNUMB(61)) = 6
      INVVNM(NVNUMB(62)) = 6

      DO J=1,JPNVS
        ZLOGP(J) = LOG( REF_STAT(J,1) )
      ENDDO

      DO J=1,JPNVS-1
        ZOUAVE(J) =  1. / ( ZLOGP(J) - ZLOGP(J+1) )
      ENDDO

!-------------------------------------------------------------------

!  - 1 -  Boucle sur les observations
!         ---------------------------

      DO JO=1,KNBOBS
        IADO   = KADRO(JO)
        IOTP   = INT(POBS(IADO+NCMOTP))
        IOCH   = INT(POBS(IADO+NCMOCH))
        ITPM   = KBITLU(IOCH,1,10)
        INOSB  = KBITLU(IOCH,11,7)
        INLV   = INT(POBS(IADO+NCMNLV))
        ICMHLN = INT(POBS(IADO+NCMHLN))
        ICMBLN = INT(POBS(IADO+NCMBLN))
        IF ( ITPM.EQ.NSTOVS .OR. 
     &       ITPM.EQ.NGTHR1 .OR. ITPM.EQ.NGTHR2 ) CYCLE
!
        ISTP = ICDOTP(IOTP)*ICDSB(INOSB) + INVTPM(ITPM)

!-------------------------------------------------------------------

!  - 2 -  Boucle sur les wagons
!         ---------------------

        DO JW=1,INLV
          INIVO  = 0
          ZPRESS = 1.
          IADW   = IADO + ICMHLN + (JW-1)*ICMBLN
          IVNM   = INT(POBS(IADW+NCMVNM))
          IPAR   = INVVNM(IVNM)

!  saisie des ecarts-type d'erreur de representativite
!  et de persistance

          POBS(IADW+NCMRER) = 0.
          POBS(IADW+NCMPER) = 0.

!  saisie de l'ecart-type d'erreur d'obs. final par defaut

          POBS(IADW+NCMFOE) = POBS(IADW+NCMOER)
          IF ( IPAR.EQ.0 ) CYCLE

!  saisie de l'ecart-type d'erreur d'obs. final 
!  pour les donnees diffusiometriques

          IF ( IPAR.EQ.6 ) THEN
             POBS(IADW+NCMOER) = 2.
             POBS(IADW+NCMFOE) = POBS(IADW+NCMOER)
             CYCLE
          ENDIF

!  recherche des indices niveaux pression idoines

          IF ( IOTP.EQ.NAIREP .OR. IOTP.EQ.NSATOB .OR.
     &         IOTP.EQ.NTEMP  .OR. IOTP.EQ.NPILOT      ) THEN
            ZPRESS = POBS(IADW+NCMPPP)
            INIVO  = 0

            DO JNIV=JPNVS-1,1,-1
              IF ( ZPRESS.GT.REF_STAT(JNIV+1,1) ) INIVO = JNIV
            ENDDO
          ENDIF

!  saisie de l'ecart-type d'erreur d'observation

          IF ( IOTP.EQ.NSATEM ) THEN
            IF ( IVNM.NE.NVNUMB(4) ) CYCLE
            PRESB  = POBS(IADW+NCMPRL)
            PRESH  = POBS(IADW+NCMPPP)
            INDCOU = 0
            ZEPS   = 1.E-5

            POBS(IADW+NCMOER) = 9999.99
            DO JB=1,JPNVS-1
              DO JH=JB+1,JPNVS
                INDCOU = INDCOU + 1
                ZECT   = REF_STAT(JB,1) - REF_STAT(JB+1,1) - ZEPS
                IF ( ABS(PRESB-REF_STAT(JB,1)).LT.ZECT .AND.
     &               ABS(PRESH-REF_STAT(JH,1)).LT.ZEPS       ) 
     &            POBS(IADW+NCMOER) = ETEOST(INDCOU)
              ENDDO
            ENDDO

            IF ( ABS(PRESH-70000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(7)
            ELSEIF ( ABS(PRESH-50000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(6)
            ELSEIF ( ABS(PRESH-30000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(5)
            ELSEIF ( ABS(PRESH-10000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(4)
            ELSEIF ( ABS(PRESH-5000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(3)
            ELSEIF ( ABS(PRESH-3000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(2)
            ELSEIF ( ABS(PRESH-1000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(1)
            ELSE
              WRITE (NULOUT,*) ' SATEM bizarre  P bas ',
     &                         PRESB,' P haut ', PRESH
            ENDIF

          ELSEIF ( IOTP.EQ.NAIREP .OR. IOTP.EQ.NSATOB .OR.
     &             IOTP.EQ.NTEMP  .OR. IOTP.EQ.NPILOT      ) THEN
            IF ( INIVO .EQ. 0 ) THEN
              POBS(IADW+NCMOER) = ECTERO(IOTP,ISTP,IPAR,JPNVS)
            ELSE
              POBS(IADW+NCMOER) = ZOUAVE(INIVO) *
     &  ( (ZLOGP(INIVO)-LOG(ZPRESS))*ECTERO(IOTP,ISTP,IPAR,INIVO+1) +
     &    (LOG(ZPRESS)-ZLOGP(INIVO+1))*ECTERO(IOTP,ISTP,IPAR,INIVO)   )
            ENDIF
          ELSE
            POBS(IADW+NCMOER) = ECTERO(IOTP,ISTP,IPAR,1)
          ENDIF

!  saisie de l'ecart-type d'erreur d'obs. finale

          POBS(IADW+NCMFOE) = POBS(IADW+NCMOER)
        ENDDO
      ENDDO

!-------------------------------------------------------------------

      RETURN
      END
