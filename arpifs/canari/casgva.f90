      SUBROUTINE CASGVA (KTYPA,PDISTR,KMXGSL,KMXGQ,PLAT,PLON,KH,KTSK)
!****------------------------------------------------------------------
!****  CASGVA :  selection geographique des observations autour d'une
!****  ------    verticale
!****
!****  Auteurs : YD 06/89, 11/89, MCP 03/90, VC 08/92
!****------------------------------------------------------------------
!**
!  ENTREE : KTYPA : type d'analyse (0 OU 1-10)
!  ------   PDISTR: distance maximale de recherche des observations
!           KMXGSL: nombre maximum d'observation par type
!           KMXGQ : nombre maximum d'obs. par type et par secteur
!           PLAT  : latitude en radian
!           PLON  : longitude en radian
!           KH    : point traite --> position sur l'horizontale
!           KTSK  : numero de tache

!  SORTIE : implicite dans common QANADA
!  ------

!  DESCRIPTION:     CONSTITUTION DU TABLEAU NIASELG CONTENANT NINSELG
!  -----------      ADRESSES D'OBSERVATIONS (ET ALIMENTATION RZDSELG
!                   ET NIQSELG) SELECTIONNEES AU VOISINAGE DE LA
!                   VERTICALE DE COORDONNEES (PLAT,PLON) SELON DES
!                   CRITERES GEOGRAPHIQUES FIXES PAR (PDISTR,KMXGSL,KMXGQ).
!**
!****------------------------------------------------------------------

      USE YOMCOCTP , ONLY : NTEMP    ,NSATEM
      USE PARDIMO  , ONLY : JPNOTP
      USE YOMOBA   , ONLY : MNBOTP
      USE QANADA   , ONLY : NINSELG


!  TYPES ET DIMENSIONS DES ARGUMENTS

      INTEGER KTYPA, KH, KTSK
      REAL    PLAT, PLON, PDISTR(JPNOTP)
      INTEGER KMXGSL(JPNOTP), KMXGQ(JPNOTP)

!  NOMBRE MIMIMUM DE TEMP DISPONIBLES AUTOUR D'UN SATEM A CONTROLER
!  A PARTIR DUQUEL ON N'UTILISE PAS D'AUTRES SATEM POUR LE CONTROLER.

      PARAMETER (JPSATE=3, JPSEPT=7)

      INTEGER JJ, ITYPO(JPSEPT)

!**--------------------------------------------------------------------
!** - 1 - PREAMBULE
!**       ---------


      DO JI = 1 , JPNOTP
        NINSELG(JI,KH,KTSK) = 0
      ENDDO

!**--------------------------------------------------------------------
!** - 2 - SELECTION GEOGRAPHIQUE PAR TYPE D'OBS
!**       -------------------------------------


      DO JJ = 1 , JPSEPT
        IF ( MNBOTP(JJ).NE.0 .AND. KMXGSL(JJ).NE.0 ) THEN
          IF ( KTYPA.NE.NSATEM .OR. JJ.NE.NSATEM .OR.
     &     NINSELG(NTEMP,KH,KTSK).LE.JPSATE )     THEN
            CALL CASGRA(KTYPA,JJ,KH,KTSK,PLAT,PLON,PDISTR(JJ),
     &       KMXGSL(JJ))
            IF ( KMXGQ(JJ).GT.0 ) THEN
              CALL CASGQA(KMXGQ(JJ),KMXGSL(JJ),PLAT,PLON,JJ,KH,KTSK)
            ENDIF
          ENDIF
        ENDIF
      ENDDO

!**--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CASGVA
