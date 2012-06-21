      SUBROUTINE CALINA( PMAT, PBBB, POIDS, KDIMAT, KDIBBB, KDIPOI,
     &                   KNPRM, KNV, KITER)
!****-------------------------------------------------------------------
!****  DK CALINA : Resolution du systeme lineaire  de l'interpolation
!****     ------   optimale.
!****
!****   Auteurs :        MCP 02/90; PB 06/91; PC 12/91; VC 08/92
!****-------------------------------------------------------------------
#ifdef DOC
!***
!*** But : resolution du systeme lineaire de l'interpolation optimale
!*** ---   Utilisation  du  sous-programme  MINV. Eventuellement,  on
!***       augmente l'effet de pepite de la matrice pour faciliter la
!***       convergence lorsque le systeme est mal conditionne.
!***
!*** Sequence d'appel     : CALL CALINA( PMAT   , PBBB   , POIDS  ,
!*** ----------------                    KDIMAT , KDIBBB , KDIPOI ,
!***                                     KNPRM  , KNV    , KITER  )
!***
!*** Arguments d'entree   :
!*** ------------------
!***   PMAT   : matrice carree (premier membre du systeme lineaire)
!***   PBBB   : matrice rectangulaire (second membre du systeme lineaire)
!***   KDIMAT : espacement entre deux colonnes consecutives de PMAT
!***   KDIBBB : espacement entre deux colonnes consecutives de PBBB
!***   KDIPOI : espacement entre deux colonnes consecutives de POIDS
!***   KNPRM  : nombre total de predicteurs
!***            = rang de la sous-matrice utile de PMAT
!***            = nombre de lignes utiles de PBBB (et de POIDS)
!***   KNV    : nombre total de predictants
!***            = nombre de colonnes de PBBB (et de POIDS)
!***
!*** Arguments de sortie  :
!*** -------------------
!***   POIDS  : coefficients, solutions du systeme lineaire
!***   KITER  : nombre d'iterations necessaires pour la resolution du
!***            systeme lineaire (negatif si divergence de l'algorithme)
!***
!*** Sous-programme amont : CANADA
!*** --------------------
!***
!*** Sous-programmes aval : MINV
!*** --------------------
!***
!*** COMMON utilises      : 
!*** ---------------
!***
!*** Algorithme : (idem EMERAUDE)
!*** ----------
!***
!*** Verification du bon conditionnement du systeme lineaire :
!*** -------------------------------------------------------
!***   On fait l'hypothese que  les valeurs propres v1,v2,..,vN de la
!***   matrice du systeme sont en progression geometrique: v, k.v,..,
!***   k**(N-1).v . Ceci est  legitime puisque la matrice en question
!***   est grosso-modo une matrice de correlation donc diagonalisable
!***   et que  la matrice diagonalisee  represente la matrice du sys-
!***   teme  que l'on  aurait a  resoudre  en  presence  du fameux et
!***   mythique  "reseau  equivalent  d'observations  independantes":
!***   dans ce cas, l'influence propre de chaque station independante
!***   decroit rapidement et l'hypothese de  decroissance geometrique
!***   est raisonnable.
!***   Le critere de bon conditionnement est choisi egal a:
!***                C = ( DET / Trace**N ) ** 1/(N-1)
!***   Dans le cas de valeurs propres a progression geometrique, C ne
!***   depend que de k et de N, ce qui permet de le tabuler. Des lors
!***   on  introduit  alpha ( alpha = k**(N-1) ), rapport  entre  les
!***   valeurs  propres extremes  (ex:10-5), et on  tabule pour cette
!***   valeur (d'ou le tableau ZSTABL).
!***
!***   Utilisation pratique: on calcule C pour  la matrice du systeme
!***   lineaire a resoudre. C nous fournit  indirectement une estima-
!***   tion de alpha  (si l'hypothese de decroissance geometrique est
!***   verifiee).  La matrice  est donc dite  bien conditionnee  si C
!***   calcule est plus grand C tabule pour la  valeur N du nombre de
!***   predicteurs.
!****-------------------------------------------------------------------
#endif

      INTEGER KDIMAT, KDIBBB, KDIPOI, KNPRM, KNV
      REAL    PMAT(KDIMAT,KDIMAT), PBBB(KDIBBB,KNV), POIDS(KDIPOI,KNV)

      REAL ZMAT(KNPRM,KNPRM+KNV), ZSCRA(KNPRM,3)

!  nombre maximum de tentatives de resolution du systeme lineaire

      PARAMETER ( JPITER = 3 )

!  mode de fonctionnement de MINV

      PARAMETER ( JPMODE = 0 )

!  critere de convergence pour MINV (valeurs minimales pour le
!  determinant et le critere de convergence)

      PARAMETER ( PPEPSI = 1.E-306  )

!  tableau local contenant le critere d'arret pour des matrices de taille =<100

      REAL , DIMENSION(100)  :: ZSTABL=(/
     & 1.000000000000000,  .000009999800003,  .000176985104618,
     &  .000450873787167,  .000697558505210,  .000881234583606,
     &  .001006712169895,  .001087389012060,  .001135672976177,
     &  .001161105240316,  .001170588136043,  .001169009292691,
     &  .001159810100111,  .001145415945484,  .001127542193561,
     &  .001107406974641,  .001085878307432,  .001063576016744,
     &  .001040942735858,  .001018293737582,  .000995852189159,
     &  .000973774297967,  .000952167388122,  .000931102991627,
     &  .000910626393716,  .000890763635619,  .000871526679891,
     &  .000852917238133,  .000834929618318,  .000817552849022,
     &  .000800772267260,  .000784570706371,  .000768929384300,
     &  .000753828566573,  .000739248059233,  .000725167573121,
     &  .000711566990600,  .000698426558208,  .000685727023059,
     &  .000673449726536,  .000661576665611,  .000650090529719,
     &  .000638974719226,  .000628213350180,  .000617791248884,
     &  .000607693939084,  .000597907623848,  .000588419163783,
     &  .000579216052816,  .000570286392487,  .000561618865484,
     &  .000553202708936,  .000545027687891,  .000537084069259,
     &  .000529362596435,  .000521854464760,  .000514551297903,
     &  .000507445125245,  .000500528360282,  .000493793780065,
     &  .000487234505671,  .000480843983688,  .000474615968682,
     &  .000468544506623,  .000462623919222,  .000456848789152,
     &  .000451213946098,  .000445714453611,  .000440345596704,
     &  .000435102870175,  .000429981967594,  .000424978770930,
     &  .000420089340773,  .000415309907129,  .000410636860735,
     &  .000406066744879,  .000401596247689,  .000397222194860,
     &  .000392941542795,  .000388751372136,  .000384648881660,
     &  .000380631382516,  .000376696292785,  .000372841132342,
     &  .000369063517998,  .000365361158918,  .000361731852278,
     &  .000358173479164,  .000354684000690,  .000351261454329,
     &  .000347903950427,  .000344609668916,  .000341376856188,
     &  .000338203822140,  .000335088937369,  .000332030630506,
     &  .000329027385699,  .000326077740213,  .000323180282154,
     &  .000320333648307 /)

      SAVE ZSTABL

!**---------------------------------------------------------------------
!**  - 1 -  INITIALISATIONS DIVERSES
!**         ------------------------
!**

      KITER = 1
      ZDET  = 0.
      ILIMIT = MIN( KNPRM , 100 )
      ZTRA=SUM( (/ (PMAT(J,J),J=1,KNPRM) /) ) ** REAL(-KNPRM)

!**---------------------------------------------------------------------
!**  - 2 -  RESOLUTION DU SYSTEME APRES TEST DE CONDITIONNEMENT
!**         ET "AMELIORATION" DU SYSTEME
!**         ---------------------------------------------------
!**
 200  CONTINUE

! initialisation du tableau ZMAT utilise par MINV en entree et en sortie
      DO JL = 1,KNPRM
        DO JC = 1,KNPRM
          ZMAT(JL,JC) = PMAT(JL,JC)
        ENDDO
        DO JC = 1,KNV
          ZMAT(JL,KNPRM+JC) = PBBB(JL,JC)
        ENDDO
      ENDDO

      CALL MINV(ZMAT, KNPRM, KNPRM, ZSCRA, ZDET, PPEPSI, KNV, JPMODE)

! si la matrice est mal conditionnee, on augmente l'effet de pepite
! en accroissant les elements diagonaux

      IF (KNPRM.GT.1) THEN
        IF ( ZDET.LE.PPEPSI .OR.
     &   ZTRA*ZDET.LT.ZSTABL(ILIMIT)**REAL(KNPRM-1) ) THEN
          IF ( KITER.EQ.JPITER ) THEN
            KITER = -JPITER
            GOTO 300
          ENDIF
          KITER = KITER + 1
          ZTRA  = ZTRA * 1.1 ** REAL(-KNPRM)
          DO JJ = 1,KNPRM
            PMAT(JJ,JJ) = PMAT(JJ,JJ) * 1.1
          ENDDO
          GOTO 200
        ENDIF
      ENDIF

!**---------------------------------------------------------------------
!**  - 3 -  ECRITURE DU RESULTAT
!**         --------------------
!**
 300  CONTINUE

      DO JL = 1,KNPRM
        DO JC = 1,KNV
          POIDS(JL,JC) = ZMAT(JL,KNPRM+JC)
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALINA


