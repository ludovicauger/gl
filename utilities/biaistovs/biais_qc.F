!#####################################################################
!
!  Objet : Controles de qualite
!
!  Modules :
!      BIAIS_QC_0      03/97
!      BIAIS_QC_1      03/97
!      BIAIS_QC_2      03/97
!      BIAIS_QC_3      03/97
!      BIAIS_QC_4
!      BIAIS_QC_THIN
!      BIAIS_MASKRS
!
!#####################################################################


      LOGICAL FUNCTION LBIAIS_QC_0(KC,PTOVS)

!=====================================================================
!  Objet : Determiner si le canal est utilise
!         C  Arguments =
!     Entree  : KC = numero du canal
!               PTOVS = donnees tovs
!     Sortie  : .TRUE. = controle OK
!=====================================================================

      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(IN) :: KC
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS

      INTEGER ICIEL, IPOS
      LBIAIS_QC_0 = .TRUE.

! couverture nuageuse
      SELECT CASE(PTOVS%NCIEL)
        CASE(32)                  ! ciel clair
            ICIEL=NCCL(KC)
        CASE(8)                  ! ciel nuageux
            ICIEL=NCNU(KC)
        CASE DEFAULT
            ICIEL=0
      END SELECT

! position
      SELECT CASE(PTOVS%NPOS)
        CASE(0)                  ! terre
            IPOS=NCTER(KC)
        CASE(1)                  ! mer
            IPOS=NCMER(KC)
	    IF (PTOVS%PREDE(3) < -1.7+273.16) ! glace
     &          IPOS=IPOS*NCICE(KC)
        CASE DEFAULT
            IPOS=0
      END SELECT

      IF (ICIEL*IPOS == 0) LBIAIS_QC_0 = .FALSE.

      RETURN
      END FUNCTION LBIAIS_QC_0

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

      LOGICAL FUNCTION LBIAIS_QC_1(PTOVS,KTBD,KTSELBD)

!=====================================================================
!  Objet : Controles de qualite 
!         - elimination donnees clair/nuageux ou info absente
!         - garder donnees cote ou absente
!         - controle NSURF
!         - selection par bandes
!         - controle altitude
!  Arguments =
!     Entree  : PTOVS = donnees tovs
!               KTBD = compteur de donnees par bande
!     Sortie  : .TRUE. = controle OK
!               KTBD = compteur de donnees par bande
!  modifications
!     14/10/1998 : ITSELBD 1,3,4,1,1 -> 1,1,4,1,1
!     04/02/1999 : altitude 2000 -> 1500
!     26/03/1999 : passage version 7
!=====================================================================

      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(INOUT) :: KTBD(5)  ! entree/sortie
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS
      INTEGER, INTENT(IN) :: KTSELBD(5)  ! entree/sortie

      LBIAIS_QC_1 = .TRUE.
      vla=PTOVS%VLAT
      vlo=PTOVS%VLON

!  - 1 - indicateur de terrain - rejet absent et cote
      IF (PTOVS%NPOS  >= 2)  THEN
          LBIAIS_QC_1 = .FALSE.
          RETURN
      ENDIF

!  - 2 - indice couverture nuageuse - rejet absent et clair/nuageux
      IF ( (PTOVS%NCIEL == 0) .OR. (PTOVS%NCIEL == 16) ) THEN
          LBIAIS_QC_1 = .FALSE.
          RETURN
      ENDIF

!  - 3 - controle choix du calcul - NSURF

      IF ( ((NSURF == 1).AND.(PTOVS%NPOS /= 1)) .OR.
     &   ((NSURF == 3).AND.(PTOVS%NPOS /= 0)) ) THEN
          LBIAIS_QC_1 = .FALSE.
          RETURN
      ENDIF

!  - 4 - selection par bande

      ILAT=INT(PTOVS%VLAT/30.00001)+3
      KTBD(ILAT)=KTBD(ILAT)+1
      IF( MOD(KTBD(ILAT),KTSELBD(ILAT)) /= 0 ) LBIAIS_QC_1=.FALSE.

!  - 5 - controle Zsurf - sur terre

      IF ((PTOVS%NPOS == 0).AND.(PTOVS%VZSURF > 1500)) 
     &     LBIAIS_QC_1 = .FALSE.

      RETURN

      END FUNCTION LBIAIS_QC_1 

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      LOGICAL FUNCTION LBIAIS_QC_2(PTB)

!=====================================================================
!  Objet : Controle de qualite
!         - garder Tb entre 150K et 350K pour predicteurs
!  Arguments =
!     Entree  : PTB = Temperatures de brillances
!     Sortie  : .TRUE. = controle OK
!=====================================================================

      LBIAIS_QC_2 = .TRUE.

C Temperatures de brillance
      IF ( (PTB < 150.) .OR. (PTB > 350.) ) LBIAIS_QC_2 = .FALSE.

      RETURN
      END FUNCTION LBIAIS_QC_2

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      LOGICAL FUNCTION LBIAIS_QC_3(PTBR)

!=====================================================================
!  Objet : Controle de qualite
!         - garder residus entre -20 et 20K pour predictandes
!  Arguments =
!     Entree  : PTBR = residus
!     Sortie  : .TRUE. = controle OK
!=====================================================================

      LBIAIS_QC_3 = .TRUE.

! Residus
      IF (ABS(PTBR) > 20.)  LBIAIS_QC_3 = .FALSE.

      RETURN
      END FUNCTION LBIAIS_QC_3
!=====================================================================


      LOGICAL FUNCTION LBIAIS_QC_4(PTOVS)

!=====================================================================
!  Objet : Controle de qualite
!         - canal 8
!  Arguments =
!     Entree  : PTOVS = donnees tovs
!     Sortie  : .TRUE. = controle OK
!
!  modifications
!     14/10/98  canal 10 -> canal 8 (V10 et VT10)
!=====================================================================

      USE BIAIS_MODULE
      USE YOMBIAIS

      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS
      LBIAIS_QC_4 = .TRUE.

! recherche des coefficients
      IND=PTOVS%NPOS+1
      IF ( (PTOVS%NPOS == 1).AND.(PTOVS%PREDE(3) < -1.7+273.16) )
     &         IND=3  

! Controle canal 8
      IF (PTOVS%NCIEL == 32 ) THEN
          V8=PTOVS%VTB(2,8)
          IF (  (V8 < VT8(1,IND)).OR.(V8 > VT8(2,IND)) ) 
     &        LBIAIS_QC_4 = .FALSE.
      ENDIF

      RETURN

      END FUNCTION LBIAIS_QC_4

!=====================================================================


      LOGICAL FUNCTION LBIAIS_QC_RC(PTOVS,PTMROG,PTSROG,PFAC)

!=====================================================================
!  Objet : verifier le "rogue-test"
!     Entree  : PTOVS = donnees tovs
!               PTMROG = moyennes
!               PTSROG = ecarts-types
!               PFAC = facteur
!     Sortie  : .TRUE. = controle OK
!=====================================================================

      USE BIAIS_MODULE
      USE YOMBIAIS

      IMPLICIT LOGICAL(L)
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS
      REAL, INTENT(IN) :: PTMROG(NBCANO)
      REAL, INTENT(IN) :: PTSROG(NBCANO)
      REAL, INTENT(IN) :: PFAC

      LBIAIS_QC_RC = .TRUE.

      docanal : DO JC=1,NBCANO
        IF ( LBIAIS_QC_0(JC,PTOVS) ) THEN
          ZRES=PTOVS%VTB(2,JC)
          IF ( ABS(ZRES-PTMROG(JC)) > PTSROG(JC)*PFAC ) THEN
             LBIAIS_QC_RC = .FALSE.
             RETURN
          ENDIF
        ENDIF
      ENDDO docanal

      RETURN
      END FUNCTION LBIAIS_QC_RC

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      LOGICAL FUNCTION LBIAIS_QC_THIN(PTOVS,KTHIN)

!=====================================================================
!  Objet : thinning des donnees - calcul coeff
!
!  Arguments =
!     Entree  : PTOVS = donnees tovs
!               KTT = compteur de thinning
!     Sortie  : .TRUE. = controle OK
!               KTT = compteur de thinning
!=====================================================================

      USE BIAIS_MODULE
      USE YOMBIAIS

      TYPE (DATA_TOVS) :: PTOVS
      INTEGER, INTENT(INOUT) :: KTHIN(3)
      
      INTEGER ITREF(3)
      ITREF=(/2,4,3/)
      LBIAIS_QC_THIN = .TRUE.

      SELECT CASE (PTOVS%NPOS)
! mer - lat > 30
      CASE (1)
        IF (PTOVS%VLAT > 30.) THEN
          KTHIN(1)=KTHIN(1)+1
          IF( MOD(KTHIN(1),ITREF(1)) /= 0 ) LBIAIS_QC_THIN=.FALSE.
        ENDIF

! terre
      CASE (0)
!     latitude  60 > lat >= 30
        IF ( (PTOVS%VLAT < 60.).AND.(PTOVS%VLAT >= 30.) ) THEN
          KTHIN(2)=KTHIN(2)+1
          IF( MOD(KTHIN(2),ITREF(2)) /= 0 ) LBIAIS_QC_THIN=.FALSE.
        ENDIF
!     latitude  >= 60
        IF ( (PTOVS%VLAT  >= 60.) ) THEN
          KTHIN(3)=KTHIN(3)+1
          IF( MOD(KTHIN(3),ITREF(3)) /= 0 ) LBIAIS_QC_THIN=.FALSE.
        ENDIF

! mauvaise position
      CASE DEFAULT
          LBIAIS_QC_THIN=.FALSE.
      END SELECT

      RETURN

      END FUNCTION LBIAIS_QC_THIN

!=====================================================================

      LOGICAL FUNCTION LBIAIS_MASKRS(PLAT,PLONG)

!=====================================================================
!  Objet : masque RS
!
!  Arguments =
!     Entree  : PLAT - PLONG = latitude, longitude
!     Sortie  : .TRUE. = controle OK
!               .FALSE. = ne pas utiliser
!=====================================================================

      USE YOMBIAIS

      REAL,    INTENT(IN)  :: PLAT, PLONG
      
      ZLAT=PLAT
      ZLONG=PLONG
      IF (ZLONG < 0.0) ZLONG = ZLONG + 360.0
      IX = MOD(NINT(ZLONG),360) + 1
      IY = NINT(90.0-ZLAT) + 1
      IF (IMASK(IX,IY) == 1) THEN
        LBIAIS_MASKRS = .TRUE.
      ELSE
        LBIAIS_MASKRS = .FALSE.
      ENDIF

      RETURN
      END FUNCTION LBIAIS_MASKRS

