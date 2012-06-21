      SUBROUTINE CABANE
!****---------------------------------------------------------------------------
!****   CABANE : INITIALISATION DES PARAMETRES DU MODELE STATISTIQUE
!****   ------
!****   Auteurs :     VC  04/94, FT 05/94
!****   Modifs  :     Radi AJJAJI 06/98 introduction de ISTAGP
!****---------------------------------------------------------------------------
!  BUT : DEUXIEME ETAPE POUR L'INITIALISATION DES PARAMETRES DU MODELE
!  ---   STATISTIQUE, MISE A JOUR DE TOUS LES COEFFICIENTS.

!  ROUTINE APPELANTE :    *CALIFE*
!  -----------------
!  SOUS-PROGRAMMES APPELES :   GPPRE - CABINE -
!  -----------------------
!  ARGUMENTS D'ENTREE :   common  QAREF
!  ------------------
!  ARGUMENTS DE SORTIE :
!  -------------------
!     Explicite : aucun
!     Implicite : common  QACOSS
!-------------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NDGENL   ,NDGENG   ,NDGSAG   ,
     &            NDSUR1
      USE YOMGC    , ONLY : GELAT    ,GM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH
      USE YOMANCS  , ONLY : RADIANS  ,RDEGREES
      USE YOMCT0   , ONLY : LELAM    ,LMESSP
      USE YOMMP    , ONLY : NSTA     ,NONL     ,MYSETB   ,NPTRFLOFF
      USE QALORI   , ONLY : QCAGUE   ,RCALPH
      USE QAPASS   , ONLY : JPNVS    ,JPBLS
      USE QAREF    , ONLY : REF_STAT ,REF_SST
      USE QACOSS   , ONLY : XPPRS    ,XPLRS    ,XPOHZ    ,XPOHUR   ,
     &            XPOHUD   ,XPOSST   ,XPOHHU   ,XRMU     ,XRNU     ,
     &            XPOVZ    ,XPOVH

      IMPLICIT LOGICAL (L)

      INTEGER , ALLOCATABLE :: ISTAGP(:)
      REAL ZPHILO(JPNVS,-90:90), ZHULOC(JPNVS,-90:90)
      REAL ZPRESH(0:NFLEVG), ZPRESF(NFLEVG)

      REAL , DIMENSION(JPNVS)          :: ZEHU=(/
     &     .22, .22, .22, .22, .22, .22, .22, .22, .22, .22,
     &     .22, .22, .21, .21, .20, .20, .19, .18, .17 /)

      SAVE ZEHU
! ecart-type d'erreur sur l'humidite relative

!**----------------------------------------------------------------------------
!**  - 1 - Initialisation de coefficients.
!**        ------------------------------

      ZFPHZ  = 1.
      ZFPHUR = 1.
      ZFPHUD = 0.7
      ZFPHHU = 0.8

      ZFPVZ = 1.
      ZFPVH = 6.

      ZCOEFN = 1.2
      ZCOEFT = 0.6
      ZCOEFS = 1.4

!**----------------------------------------------------------------------------
!**  - 2 - Initialisation des parametres du modele statistique.
!**        ---------------------------------------------------

      DO JA = 1 , JPNVS
        XPPRS(JA) = REF_STAT(JPNVS+1-JA,1)
        XPLRS(JA) = LOG(REF_STAT(JPNVS+1-JA,1))
      ENDDO
      DO JB = 1 , JPNVS
        DO JL = -JPBLS , JPBLS+1
          XPOHZ(JL,JB)  = ZFPHZ  * REF_STAT(JPNVS+1-JB,6)
          XPOHUR(JL,JB) = ZFPHUR * REF_STAT(JPNVS+1-JB,6)
          XPOHUD(JL,JB) = ZFPHUD * REF_STAT(JPNVS+1-JB,6)
          XPOHHU(JL,JB) = ZFPHHU * REF_STAT(JPNVS+1-JB,6)
          ZXL  = REAL(JL) - 0.5
! rapport E.T. vent divergent / E.T. vent rotationnel par latitude
          XRMU(JL,JB) = (1.00-MAX(0.,0.15*(XPPRS(JB)-90000.)/10000.))
     &                * SIN(RADIANS*ZXL*10.)
! coefficient d'ageostrophisme par latitude
          XRNU(JL,JB) = (0.3+MAX(0.,0.6*(XPPRS(JB)-90000.)/10000.))
     &                * MAX(COS(RADIANS*ZXL*10.),SQRT(3.)*0.5)
          XPOVZ(JL,JB) = ZFPVZ * REF_STAT(JPNVS+1-JB,5)
          XPOVH(JL,JB) = ZFPVH * REF_STAT(JPNVS+1-JB,5)
        ENDDO
      ENDDO
      DO JL = -JPBLS , JPBLS+1
        XPOSST(JL) = REF_SST
      ENDDO

      JLIMNS = 25
      JLIMTR = 15

      DO JC = 1 , JPNVS
        DO JL = -90 , -JLIMNS
          ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ZCOEFS
          ZHULOC(JC,JL) = ZEHU(JC)
        ENDDO
        DO JL = -(JLIMNS-1) , -(JLIMTR+1)
          ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ( ZCOEFS +
     &      (ZCOEFT-ZCOEFS) * REAL(JL+JLIMNS) / REAL(JLIMNS-JLIMTR) )
          ZHULOC(JC,JL) = ZEHU(JC)
        ENDDO
        DO JL = -JLIMTR , JLIMTR
          ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ZCOEFT
          ZHULOC(JC,JL) = ZEHU(JC)
        ENDDO
        DO JL = JLIMTR+1 , JLIMNS-1
          ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ( ZCOEFT +
     &      (ZCOEFN-ZCOEFT) * REAL(JL-JLIMTR) / REAL(JLIMNS-JLIMTR) )
          ZHULOC(JC,JL) = ZEHU(JC)
        ENDDO
        DO JL = JLIMNS , 90
          ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ZCOEFN
          ZHULOC(JC,JL) = ZEHU(JC)
        ENDDO
      ENDDO

!**----------------------------------------------------------------------------
!**  - 3 - Interpolations verticales.
!**        -------------------------

!  ILAT est l'indice de la latitude la plus proche dans ZPHILO et ZHULOC.
!  Calcul par GPPRE des niveaux pressions de la verticale de reference
!  ou calculer les ecart-types, et interpolations par CABINE.

! NB : cela fait que les data sont en niveaux sigma variable avec VAH et VBH !
      ZPRESH(NFLEVG)=101325.
      CALL GPPRE(1, 1, 1, NFLEVG, VAH, VBH, ZPRESH, ZPRESF)

      IF (LMESSP) THEN
        ISTLAT=1
        IENDLAT=NDGENL
      ELSE
        ISTLAT=NDGSAG
        IENDLAT=NDGENG
      ENDIF
      IF (LELAM.AND.LMESSP) THEN
        ALLOCATE(ISTAGP(ISTLAT:IENDLAT))
        IROF = 1
        DO JGL=ISTLAT,IENDLAT
          ISTAGP(JGL)=IROF
          IROF=IROF+NONL(NPTRFLOFF+JGL,MYSETB)
        ENDDO
      ENDIF
      DO JGL = ISTLAT , IENDLAT
        IF (LMESSP) THEN
          IROF=NSTAGP(JGL)-1
          IF (LELAM ) IROF=ISTAGP(JGL)-1
          ISLON=NSTA(NPTRFLOFF+JGL,MYSETB)
          INLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
        ELSE
          IROF=NSTAGP(JGL)
          ISLON=0
          INLON=NLOEN(JGL)+NDSUR1-1
        ENDIF
        DO JLON = ISLON , INLON
          IND=IROF+JLON
          ZGM = GM(IND)
          IF (LELAM) ZGM = 3.5
          QCAGUE(1,IND) = EXP( RCALPH * (1./ZGM - ZGM) )
          QCAGUE(2,IND) = 1. / SQRT(QCAGUE(1,IND))
          ILAT = NINT(RDEGREES*GELAT(IND))
          CALL CABINE(ZPHILO(1,ILAT),ZHULOC(1,ILAT),ZPRESF,IND)
        ENDDO
      ENDDO
      IF (ALLOCATED(ISTAGP)) DEALLOCATE (ISTAGP)

! RCAUTE n'est pas utilise !

!**-----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CABANE
