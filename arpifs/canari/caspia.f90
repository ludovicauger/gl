      SUBROUTINE CASPIA( KANTY  , LDVERT , LDFLAJ , PDELTA , PDELPI ,
     &                   PRESS  , KH,      KTASK,
     &                   KASELS , KOSELS , PDSELS , KNSELS , KNOUT  )
!-----------------------------------------------------------------------
!  DK CASPIA : Selection de  predicteurs  interessants  dans  une
!  ---------   couche de  pression, parmi un  ensemble d'observa-
!              tions selectionnees autour d'un point
!  auteur        : M-C.Pierrard 05/90
!  modifications : Ph.Caille 09/92
!                  Ph.Caille 04/96  passage du CMAFOC au CMAFOC
!--------------------------------------------------------------------

      USE QAPABL   , ONLY : JPKZMA
      USE QAPAVU   , ONLY : JPNVY    ,JPNINV   ,JPPXHU   ,JPPXSN
      USE PARDIMO  , ONLY : JPNOTP
      USE QAVARA   , ONLY : NVXINV
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,
     &            NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMPRL   ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE QAKEKI   , ONLY : NCQFCO   ,NCQFIN
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMLUN   , ONLY : NULOUT
      USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG

#ifdef DOC
!  But : ut supra
!  ---
!    constitution  des tableaux  sus-mentionnes,  notamment  KASELS
!    contenant KNSELS adresses de predicteurs extraits des observa-
!    tions  selectionnees   geographiquement  au  voisinage  de  la
!    verticale. Les types de predicteur
!    a extraire  sont  indiques  par le  tableau  de flags logiques
!    LDFLAJ. Les predicteurs  doivent se trouver dans la  couche de
!    pression (PRESS-PDELTA,PRESS+PDELTA) ou (0,PRESS+PDELTA) selon
!    la valeur  de LDVERT. De  plus les  predicteurs  extraits d'un
!    meme message doivent etre distants d'au moins PDELPI; certains
!    niveaux  des  profils  sont donc  supprimes. En  revanche  les
!    niveaux les plus proches de PRESS sont privilegies.

!  Arguments d'entree   :
!  ------------------
!    KANTY   : type  d'analyse  (normale ou  controle de  coherence
!              spatiale)
!    LDVERT  : mode de selection
!              = .TRUE.   selection sur la verticale
!              = .FALSE.  selection sur un seul niveau
!    LDFLAJ  : flags indiquant les variables de la table NVY a uti-
!              liser comme predicteurs
!    PDELTA  : distance verticale de selection, en pression (en Pa)
!    PDELPI  : interdistance minimale entre deux niveaux selection-
!              nes a partir du meme message (en Pa)
!    PRESS   : si LDVERT = .FALSE.  pression du point (en Pa)
!              si LDVERT = .TRUE.   pression du niveau le plus bas
!    KH      : position du point de travail
!    KTASK   : numero de la tache d'execution

!  Arguments de sortie  :
!  -------------------
!    KASELS  : tableau  contenant, pour chaque type  de predicteurs
!              de la table NVY les adresses des predicteurs retenus
!    KOSELS  : adresse de  l'observation  contenant  le  predicteur
!              situe a l'adresse KASELS
!    PDSELS  : distance avec le predicteur situe a l'adresse KASELS
!    KNSELS  : nombre de predicteurs de chaque type selectionnes
!    KNOUT   : nombre total  de predicteurs  (somme des KNSELS); ce
!              nombre est  utile pour dimensionner  les matrices de
!              variances-covariances

!  Sous-programme amont : CASSVA
!  --------------------
!  Sous-programmes aval : WHENFLT
!  --------------------
!  COMMON utilises      : QAVARA   - QAKEKI
!  ---------------        YOMDDROA - YOMOAHDR - YOMOABDY
!                         YOMVNMB - YOMOCTP  - YOMOBA
!                         YOMLUN   - YOMCST   - YOMDIMO
!  Algorithme :
!  ----------
!    - initialisation des tableuax de sortie
!    - pour chaque type d'observation
!       - recherche des bornes de la couche de pression
!       - pour chaque observation selectionnee
!          - positionnement par rapport  aux bornes de la couche de
!            chaque predicteur possible
!          - selection des predicteurs effectivement dans la couche
!          - selection des predicteurs au code NCFINA souhaite
!          - application des contraintes d'interdistances en privi-
!            legiant les niveaux les plus proches du niveau analyse
!          - saisie des informations utiles (remplissage de KASELS,
!            KOSELS,etc...)
!          - si le  nombre maximum  de predicteurs  selectionnables
!            est  atteint,  impression  d'un message  et fin  de la
!            selection
!--------------------------------------------------------------------
#endif


      LOGICAL LDFLAJ(0:JPNINV), LDVERT
      REAL    PDELTA(JPNOTP), PDSELS(JPNVY,JPKZMA)
      INTEGER KASELS(JPNVY,JPKZMA), KOSELS(JPNVY,JPKZMA), KNSELS(JPNVY)

!  PARAMETER local utilise pour gagner du temps
      PARAMETER ( JPMXWG = 5000 )

      INTEGER   IAWAG(JPNVY,JPMXWG),IAGARD(JPMXWG)
      INTEGER   INEXT(JPNVY),IPROCH(JPNVY)
      INTEGER   IAWAG1(JPMXWG),IAWAG2(JPMXWG),INUM1(JPMXWG)
      REAL      ZPRES1(JPMXWG),ZPRES2(JPMXWG),ZINPR1(JPMXWG)
      REAL      ZPRESS(JPNVY,JPMXWG),ZABDEL(JPNVY)

#include "fcobs.h"
#include "qabitu.h"

!--------------------------------------------------------------------
!  - 1 -  Preambule
!         ---------


      KNSELS(:) = 0
      KNOUT     = 0

!--------------------------------------------------------------------
!  - 2 -  Recherche des predicteurs retenus dans le tableau ldflaj
!         --------------------------------------------------------

!  ne sont selectionnes que les predicteurs a un niveau de pression
!  adequat et tels que:

!    NCQFCO = 1   pour une analyse quelconque
!    NCQFCO = 1   lors du controle de coherence spatiale si le parametre
!                 est suppose bon ou douteux
!    NCQFIN <> 1  lors du controle de coherence spatiale si le parametre
!                 est suppose mauvais


!  boucle sur les types d'observations
      JDEC = 0
      DO JTYP = 1 , JPNOTP
        IF (PDELTA(JTYP).LE.0.) GOTO 254

        IF ( LDVERT ) THEN
          ZPHAUT = 0.
          ZPBAS  = PRESS + PDELTA(JTYP)
        ELSE
          ZPHAUT = PRESS - PDELTA(JTYP)
          ZPBAS  = PRESS + PDELTA(JTYP)
        ENDIF

!  boucle sur les observations selectionnees

        DO JOB = 1 , NINSELG(JTYP,KH,KTASK)

!   - 2.1 -  Positionnement des predicteurs retenus par rapport
!            a la couche (zphaut,zpbas)

          IADO   = NIASELG(JDEC+JOB,KH,KTASK)
          INWAG  = INTREA(ROBSAR(IADO+NCMNLV))
          ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
          ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
          ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
          ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
          INBWAG = 0
          IADW   = IADO + ICMHLN

          DO JWAG = 1 , INWAG
            ICODY = INTREA(ROBSAR(IADW+NCMVNM))

            IF ( LDFLAJ(ICODY) ) THEN
              INBWAG = INBWAG + 1
              IAWAG1(INBWAG) = IADW

              IF ( ICODY.EQ.NVNUMB(4) ) THEN
! cas des epaisseurs
                ZPRES1(INBWAG) = ( ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO)
     &           + ROBSAR(IADW+NCMPRL) ) * 0.5
              ELSE
                ZPRES1(INBWAG) = ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO)
              ENDIF

              ZINPR1(INBWAG) = ( ZPRES1(INBWAG) - ZPBAS ) *
     &         ( ZPRES1(INBWAG) - ZPHAUT )
            ENDIF

            IADW = IADW + ICMBLN
          ENDDO

!  - 2.2 -  Selection des predicteurs situes dans la couche

          INEXT  = 0
          IPROCH = 0

          DO JVAR = 1 , JPNVY
            ZABDEL(JVAR) = PDELTA(JTYP)
          ENDDO

          ILNUM1 = 0
          CALL WHENFLT(INBWAG,ZINPR1,1,0.,INUM1,ILNUM1)

!  - 2.3 -  Selection des predicteurs au code final adequat pour
!           l'analyse souhaitee (fonction de l'analyse demandee)

          INBWAG = 0
          DO JWAG = 1 , ILNUM1
            IFLG         = INTREA(ROBSAR(IAWAG1(INUM1(JWAG))+NCMFLG))
            IF (( KANTY.LE.10 .AND. KBITLU(IFLG,NCQFCO,1).EQ.1 ) .OR.
     &          ( KANTY.GT.10 .AND. KBITLU(IFLG,NCQFIN,1).NE.1 )) THEN
              INBWAG = INBWAG+1
              IAWAG2(INBWAG) = IAWAG1 ( INUM1(JWAG) )
              ZPRES2(INBWAG) = ZPRES1 ( INUM1(JWAG) )
            ENDIF
          ENDDO

          DO JWAG = 1 , INBWAG
            IVNM  = INTREA(ROBSAR(IAWAG2(JWAG)+NCMVNM))
            ICODY = NVXINV(IVNM)
            IF (ICODY.EQ.JPPXSN) ICODY=JPPXHU
            INEXT(ICODY)               = INEXT(ICODY) + 1
            IAWAG(ICODY,INEXT(ICODY))  = IAWAG2(JWAG)
            ZPRESS(ICODY,INEXT(ICODY)) = ZPRES2(JWAG)
            ZDEL = ABS ( ZPRES2(JWAG) - PRESS )
            IF ( ZDEL.LT.ZABDEL(ICODY) ) THEN
              ZABDEL(ICODY) = ZDEL
              IPROCH(ICODY) = INEXT(ICODY)
            ENDIF
          ENDDO

!  - 2.4 -  application des contraintes d'interdistances en donnant la 
!           preference aux observations les plus proches du niveau a analyser

!  ATTENTION : la demarche utilisee repose sur le fait que dans un message les 
!  ---------   differents parametres sont ranges par ordre de pression decroissante

          DO JVAR = 1 , JPNVY

            IF ( INEXT(JVAR).GE.1 ) THEN
              INGARD = 1
              IAGARD(INGARD) = IAWAG(JVAR,IPROCH(JVAR))
              II     = IPROCH(JVAR)

              DO JEXT = IPROCH(JVAR)-1 , 1 , -1
                ZDIF = ZPRESS(JVAR,JEXT) - ZPRESS(JVAR,II)
                IF ( JVAR.EQ.1 ) THEN
                  ZDTO = PDELPI / EXP(ZPRESS(JVAR,II))
                ELSE
                  ZDTO = PDELPI * 1.E-5
                ENDIF
                IF ( ZDIF.GE.ZDTO ) THEN
                  INGARD         = INGARD + 1
                  IAGARD(INGARD) = IAWAG(JVAR,JEXT)
                  II             = JEXT
                ENDIF
              ENDDO

              II = IPROCH(JVAR)

              DO JEXT = IPROCH(JVAR)+1 , INEXT(JVAR)
                ZDIF = ZPRESS(JVAR,II) - ZPRESS(JVAR,JEXT)
                IF ( JVAR.EQ.1 ) THEN
                  ZDTO = PDELPI / EXP(ZPRESS(JVAR,II))
                ELSE
                  ZDTO = PDELPI * 1.E-5
                ENDIF
                IF ( ZDIF.GE.ZDTO ) THEN
                  INGARD         = INGARD + 1
                  IAGARD(INGARD) = IAWAG(JVAR,JEXT)
                  II             = JEXT
                ENDIF
              ENDDO

!  - 2.5 -  stockage des adresses et autres renseignements

              DO JGARD = 1 , INGARD
                KNSELS(JVAR)       = KNSELS(JVAR) + 1
                KNOUT              = KNOUT + 1
                INSEL              = KNSELS(JVAR)
                KASELS(JVAR,INSEL) = IAGARD(JGARD)
                KOSELS(JVAR,INSEL) = IADO
                PDSELS(JVAR,INSEL) = RZDSELG(JDEC+JOB,KH,KTASK)
                IF ( INSEL.EQ.JPKZMA ) THEN
                  WRITE (NULOUT,261) JPKZMA,JVAR,PRESS
                  GOTO 300
                ENDIF
              ENDDO

            ENDIF
          ENDDO
        ENDDO
 254    CONTINUE
        JDEC = JDEC + NINSELG(JTYP,KH,KTASK)
      ENDDO

!  - 2.6 -  formats

 261  FORMAT(' Debordement dans CASPIA: maximum atteint (',I3,
     &       ') pour JVAR=',I3,' en un point pres.:',F8.1)

!--------------------------------------------------------------------
 300  RETURN
      END SUBROUTINE CASPIA
