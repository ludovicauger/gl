SUBROUTINE CASPIA(ROBODY,KANTY,LDFLAJ,PDELTA,PDELPI,PRESS,PPHAUT,PPBAS,KH,KTASK, &
 & KMXSELG,KMXWAG,KALLWAG,KASELS,KOSELS,PDSELS,PDIFORO,PDIFLSM,KNSELS,KNOUT)
!-----------------------------------------------------------------------
!   CASPIA : Selection de predicteurs interessants dans une couche
!   ------   de pression, parmi un ensemble d'observations selectionnees
!            autour d'un point.

!   auteur : M.-C. Pierrard 05/90
!--------------------------------------------------------------------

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
!    KH      : nombre de points de travail
!    KTASK   : numero de la tache d'execution
!    KMXSELG : maximum number of selected obs (to dimension local arrays)
!    KMXWAG  : maximum number of selected obs (to dimension local arrays)
!    KALLWAG : maximum sum of all wagons per selected obs (to dimension local arrays)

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

!  Modifications:
!  -------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   O.Spaniel     03-04-15 cleaning-a same named entity from modules
!   R. El Khatib  04-Sep-2011 Optimizations
!   C. Soci       28-Feb-2012 Orog + lsm diff for Mesan corr fct
!   K. Yessad (July 2014): Move some variables.
!   D.Puech     03/2019  Cleaning 
!--------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE QAPABL   , ONLY : JPKZMA
USE QAPAVU   , ONLY : JPNVY  
USE PARDIMO  , ONLY : JPNOTP
USE YOMLUN   , ONLY : NULOUT
USE QAVARA   , ONLY : NVXINV
USE QAKEKI   , ONLY : NFLFINAL  
USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG  ,RZDOROG  , RZDLSMG
USE YOMMP0   , ONLY : LOPT_SCALAR
USE VARNO_MODULE, ONLY : VARNO, NVNUMAX
USE QALORI   , ONLY : LMESCAN
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

!--------------------------------------------------------------------

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT) :: ROBODY
INTEGER(KIND=JPIM),INTENT(IN)    :: KANTY
INTEGER(KIND=JPIM),INTENT(IN)    :: KH
LOGICAL           ,INTENT(IN)    :: LDFLAJ(NVNUMAX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELTA(JPNOTP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELPI
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESS(KH)
REAL(KIND=JPRB),INTENT(IN)       :: PPBAS(JPNOTP,KH), PPHAUT(JPNOTP,KH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KTASK
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXSELG
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXWAG
INTEGER(KIND=JPIM),INTENT(IN)    :: KALLWAG
INTEGER(KIND=JPIM),INTENT(OUT)   :: KASELS(JPNVY,JPKZMA,KH)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KOSELS(JPNVY,JPKZMA,KH)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDSELS(JPNVY,JPKZMA,KH)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIFORO(JPNVY,JPKZMA,KH)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIFLSM(JPNVY,JPKZMA,KH)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNSELS(JPNVY,KH)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNOUT(KH)

!--------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IAWAG(JPNVY,KMXWAG), INEXT(JPNVY), IPROCH(JPNVY)
INTEGER(KIND=JPIM) :: IAWAG1(KMXWAG,KMXSELG), INWAG(KMXSELG), IADO(KMXSELG)
INTEGER(KIND=JPIM) :: IOB(KALLWAG), IWG(KALLWAG)
INTEGER(KIND=JPIM) :: IADW, IVARNO, IFLG, II, INSEL, IVNM, IDEC, JEXT, IWAGOBS, JWO
INTEGER(KIND=JPIM) :: JOB, JTYP, JVAR, JWAG, IDECOB, IDEPTH, INRST, IVARWAG, JH

REAL(KIND=JPRB) :: ZPRESS(JPNVY,KMXWAG), ZABDEL(JPNVY), ZPRES1(KMXWAG,KMXSELG)
REAL(KIND=JPRB) :: ZDEL(KMXWAG,KMXSELG), ZDIF, ZDTO, ZINPR1, ZDEL1, ZPHAUT, ZPBAS

LOGICAL :: LLWAG1(KMXWAG,KMXSELG), LLWAG2(KMXWAG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------

#include "qabitu.func.h"

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASPIA',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------
!  - 1 -  Preambule
!         ---------

KNSELS(:,:) = 0
KNOUT(:)    = 0
PDIFORO(:,:,:) = 0.0_JPRB
PDIFLSM(:,:,:) = 0.0_JPRB

!--------------------------------------------------------------------
!  - 2 -  Recherche des predicteurs retenus dans le tableau ldflaj
!         --------------------------------------------------------

!  ne sont selectionnes que les predicteurs a un niveau de pression
!  adequat et tels que:

!    datum_anflag.final bit1 = 1   pour une analyse quelconque
!    datum_anflag.final bit1 = 1   lors du controle de coherence spatiale si le parametre
!                 est suppose bon ou douteux
!    datum_anflag.final bit4 <> 1  lors du controle de coherence spatiale si le parametre
!                 est suppose mauvais

DO JH = 1 , KH

!  boucle sur les types d'observations
  IDEC = 0
  LOOPTYP: DO JTYP = 1 , JPNOTP
    IF (PDELTA(JTYP) > 0.0_JPRB) THEN

      ZPHAUT=PPHAUT(JTYP,JH)
      ZPBAS=PPBAS(JTYP,JH)

!   boucle sur les observations selectionnees

      DO JOB = 1 , NINSELG(JTYP,JH,KTASK)
        IADO(JOB)  = NIASELG(IDEC+JOB,JH,KTASK)
        INWAG(JOB) = ROBODY%REPORT_END_ROW(IADO(JOB))+1 - ROBODY%REPORT_START_ROW(IADO(JOB))
      ENDDO

!cdir novector
      DO JVAR = 1 , JPNVY
        IPROCH(JVAR) = 0 
        ZABDEL(JVAR) = PDELTA(JTYP)
      ENDDO

      IF (LOPT_SCALAR) THEN

        DO JOB = 1 , NINSELG(JTYP,JH,KTASK)
          DO JWAG = 1 , INWAG(JOB)
            LLWAG1(JWAG,JOB)=.FALSE.
          ENDDO
        ENDDO

        DO JOB = 1 , NINSELG(JTYP,JH,KTASK)
          DO JWAG = 1 , INWAG(JOB)

            IADW  = ROBODY%REPORT_START_ROW(IADO(JOB))+JWAG-1
            IVARNO = ROBODY%BODY%VARNO(IADW)
            IF (LDFLAJ(IVARNO)) THEN
!             Compute the pressure
              IF ( IVARNO == VARNO%DZ ) THEN
!               cas des epaisseurs
                ZPRES1(JWAG,JOB) = (ROBODY%BODY%MF_LOG_P(IADW)+ROBODY%BODY%VERTCO_REFERENCE_2(IADW))*0.5_JPRB
              ELSE
                ZPRES1(JWAG,JOB) = ROBODY%BODY%MF_LOG_P(IADW)
              ENDIF
!             - 2.1 -  Positionnement des predicteurs retenus par rapport a la couche (zphaut,zpbas)
              ZINPR1 = (ZPRES1(JWAG,JOB)-ZPBAS) * (ZPRES1(JWAG,JOB)-ZPHAUT)
!           - 2.2 -  Selection des predicteurs situes dans la couche
              IF (ZINPR1 <  0.0_JPRB) THEN
!             - 2.3 -  Selection des predicteurs au code final adequat pour
!                      l'analyse souhaitee (fonction de l'analyse demandee)
                IFLG = ROBODY%BODY%DATUM_ANFLAG(IADW)
                IF (( KANTY <= 10 .AND. KBITLU(IFLG,NFLFINAL+1,1) == 1 ) .OR. &
                   & ( KANTY > 10 .AND. KBITLU(IFLG,NFLFINAL+4,1) /= 1 )) THEN
                  ZDEL(JWAG,JOB) = ABS ( ZPRES1 (JWAG,JOB) - PRESS(JH) )
                  LLWAG1(JWAG,JOB)=.TRUE.
                  IAWAG1(JWAG,JOB) = IADW
                ENDIF
              ENDIF
            ENDIF

          ENDDO
        ENDDO

      ELSE

        IWAGOBS=0
        DO JOB = 1 , NINSELG(JTYP,JH,KTASK)
!cdir nodep
          DO JWAG = 1 , INWAG(JOB)
            IOB(IWAGOBS+JWAG)=JOB
            IWG(IWAGOBS+JWAG)=JWAG 
          ENDDO
          IWAGOBS=IWAGOBS+INWAG(JOB)
        ENDDO

!cdir nodep
        DO JWO = 1 , IWAGOBS

          JOB=IOB(JWO)
          JWAG=IWG(JWO)
!       - 2.1 -  Positionnement des predicteurs retenus par rapport
!                a la couche (zphaut,zpbas)
          IADW  = ROBODY%REPORT_START_ROW(IADO(JOB))+JWAG-1
          IVARNO = ROBODY%BODY%VARNO(IADW)
          IF ( IVARNO == VARNO%DZ ) THEN
!         cas des epaisseurs
            ZPRES1(JWAG,JOB) = (ROBODY%BODY%MF_LOG_P(IADW)+ROBODY%BODY%VERTCO_REFERENCE_2(IADW))*0.5_JPRB
          ELSE
            ZPRES1(JWAG,JOB) = ROBODY%BODY%MF_LOG_P(IADW)
          ENDIF
          ZDEL(JWAG,JOB) = ABS ( ZPRES1 (JWAG,JOB) - PRESS(JH) )
!         - 2.2 -  Selection des predicteurs situes dans la couche
          ZINPR1 = (ZPRES1(JWAG,JOB)-ZPBAS) * (ZPRES1(JWAG,JOB)-ZPHAUT)
!         - 2.3 -  Selection des predicteurs au code final adequat pour
!                  l'analyse souhaitee (fonction de l'analyse demandee)
          IFLG = ROBODY%BODY%DATUM_ANFLAG(IADW)
          IAWAG1(JWAG,JOB) = IADW
          LLWAG1(JWAG,JOB)=LDFLAJ(IVARNO).AND.(ZINPR1 < 0.0_JPRB).AND. &
           &  ( (KANTY <= 10 .AND. KBITLU(IFLG,NFLFINAL+1,1) == 1) .OR. &
           &    (KANTY > 10 .AND. KBITLU(IFLG,NFLFINAL+4,1) /= 1) )
        ENDDO

      ENDIF

      DO JOB = 1 , NINSELG(JTYP,JH,KTASK)

        IDECOB=IDEC+JOB

!cdir novector
        DO JVAR = 1 , JPNVY
          INEXT(JVAR) = 0
        ENDDO

        DO JWAG = 1 , INWAG(JOB)
          IF (LLWAG1(JWAG,JOB)) THEN
            IVNM  = ROBODY%BODY%VARNO(IAWAG1(JWAG,JOB))
            IVARNO = NVXINV(IVNM)
            ZDEL1=ZDEL(JWAG,JOB)
            INEXT(IVARNO)               = INEXT(IVARNO) + 1
            IAWAG(IVARNO,INEXT(IVARNO))  = IAWAG1 (JWAG,JOB)
            ZPRESS(IVARNO,INEXT(IVARNO)) = ZPRES1 (JWAG,JOB)
            IF ( ZDEL1 < ZABDEL(IVARNO) ) THEN
              ZABDEL(IVARNO) = ZDEL1
              IPROCH(IVARNO) = INEXT(IVARNO)
            ENDIF
          ENDIF
        ENDDO

!  - 2.4 -  application des contraintes d'interdistances en donnant la
!           preference aux observations les plus proches du niveau a analyser

!  ATTENTION : la demarche utilisee repose sur le fait que dans un message les
!  ---------   differents parametres sont ranges par ordre de pression decroissante

        DO JVAR = 1 , JPNVY
          IVARWAG=INEXT(JVAR)
          IF ( IVARWAG >= 1 ) THEN

            INRST=IPROCH(JVAR)

            IF ( JVAR == 1 ) THEN
              ZDTO = PDELPI / EXP(ZPRESS(JVAR,INRST))
            ELSE
              ZDTO = PDELPI * 1.E-5_JPRB
            ENDIF

            LLWAG2(INRST)=.TRUE.
            II = INRST
            DO JEXT = INRST-1 , 1 , -1
              ZDIF = ZPRESS(JVAR,JEXT) - ZPRESS(JVAR,II)
              IF ( ZDIF >= ZDTO ) THEN
                LLWAG2(JEXT)=.TRUE.
                II = JEXT
              ELSE
                LLWAG2(JEXT)=.FALSE.
              ENDIF
            ENDDO
            II = INRST
            DO JEXT = INRST+1 , IVARWAG
              ZDIF = ZPRESS(JVAR,II) - ZPRESS(JVAR,JEXT)
              IF ( ZDIF >= ZDTO ) THEN
                LLWAG2(JEXT)=.TRUE.
                II = JEXT
              ELSE
                LLWAG2(JEXT)=.FALSE.
              ENDIF
            ENDDO

!  - 2.5 -  stockage des adresses et autres renseignements

            INSEL=KNSELS(JVAR,JH)

! there are too few predictants for intense vectorization:
!cdir novector
            IDEPTH=COUNT(LLWAG2(1:IVARWAG))
            IF ( INSEL+IDEPTH <= JPKZMA ) THEN
!cdir novector
              DO JEXT = 1 , IVARWAG
                IF (LLWAG2(JEXT)) THEN
                  KNOUT(JH)=KNOUT(JH) + 1
                  INSEL=INSEL + 1
                  KNSELS(JVAR,JH) = INSEL
                  KASELS(JVAR,INSEL,JH) = IAWAG(JVAR,JEXT)
                  KOSELS(JVAR,INSEL,JH) = IADO(JOB)
                  PDSELS(JVAR,INSEL,JH) = RZDSELG(IDECOB,JH,KTASK)
                  IF (LMESCAN) THEN
                    PDIFORO(JVAR,INSEL,JH)= RZDOROG(IDECOB,JH,KTASK)
                    PDIFLSM(JVAR,INSEL,JH)= RZDLSMG(IDECOB,JH,KTASK)
                  ENDIF
                ENDIF
              ENDDO
            ELSE
!         Slow motion and leave before overpassing the array bound :
              DO JEXT = 1 , IVARWAG
                IF (LLWAG2(JEXT)) THEN
                  IF (INSEL < JPKZMA) THEN 
                    KNOUT(JH)=KNOUT(JH) + 1
                    INSEL=INSEL + 1
                    KNSELS(JVAR,JH) = INSEL
                    KASELS(JVAR,INSEL,JH) = IAWAG(JVAR,JEXT)
                    KOSELS(JVAR,INSEL,JH) = IADO(JOB)
                    PDSELS(JVAR,INSEL,JH) = RZDSELG(IDECOB,JH,KTASK)
                    IF (LMESCAN) THEN
                      PDIFORO(JVAR,INSEL,JH)= RZDOROG(IDECOB,JH,KTASK)
                      PDIFLSM(JVAR,INSEL,JH)= RZDLSMG(IDECOB,JH,KTASK)
                    ENDIF
                  ENDIF
                  IF (INSEL == JPKZMA) THEN
                    WRITE (NULOUT,"(' Debordement dans CASPIA: maximum atteint (',I3,&
                      & ') pour JVAR=',I3,' en un point pres.:',F8.1)") &
                      &  JPKZMA,JVAR,PRESS
!                    GOTO 260 ! Sorry 
                    EXIT LOOPTYP
                  ENDIF
                ENDIF
              ENDDO
            ENDIF

          ENDIF
        ENDDO ! JVAR

      ENDDO ! JOB

    ENDIF
    IDEC = IDEC + NINSELG(JTYP,JH,KTASK)
  ENDDO LOOPTYP
!260 CONTINUE

ENDDO ! KH

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASPIA',1,ZHOOK_HANDLE)

END SUBROUTINE CASPIA
