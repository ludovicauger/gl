  ! <date>25/11/03</date>
  ! <author>F. Crépin</author>

  ! Compilation : utiliser GMKPACK

  ! Objet : <subject>Contient les constantes courramment utilisées.</subject>
MODULE CONSTANTES

USE PARKIND1, ONLY : JPIM, JPRB

IMPLICIT NONE

  ! arguments de FACIES
  
  INTEGER, PARAMETER :: NLATMAX=2400
  INTEGER, PARAMETER :: NLONMAX=2400
  INTEGER, PARAMETER :: NZONMAX=2400
  INTEGER, PARAMETER :: NLEVVER=105             ! nombre de niveaux verticaux
  INTEGER, PARAMETER :: NSMAX=1200              ! troncature max
  INTEGER, PARAMETER :: NMAX=340000             ! nombre de coeff spectraux max
  INTEGER, DIMENSION(NMAX) :: KTAB             ! tableau 
  INTEGER, PARAMETER :: NFIELD=3               ! nombre de champs lus
  CHARACTER(LEN=12), DIMENSION(NFIELD+1), PARAMETER :: &
       cfield=(/'PRESSION    ','FONC.COURANT','TEMPERATURE ','POT_VORTICIT'/)
  INTEGER, PARAMETER :: NFIELD_TOT=5               ! nombre de champs lus
  CHARACTER(LEN=12), DIMENSION(NFIELD_TOT), PARAMETER :: &
       cfield_tot=(/'PRESSION    ','FONC.COURANT','TEMPERATURE ','POT.VITESSE ','HUMI.SPECIFI'/)
  INTEGER, PARAMETER :: NFIELD_GP=2               ! nombre de champs lus
  CHARACTER(LEN=12), DIMENSION(NFIELD_GP), PARAMETER :: &
       cfield_gp=(/'GEOPOTENTIEL','SURFGEOPOTEN'/)
  CHARACTER(LEN=4), DIMENSION(NFIELD_GP), PARAMETER :: &
       cprefield_gp=(/'SURF','SPEC'/)
  CHARACTER(LEN=12), DIMENSION(3), PARAMETER :: &
       cfield1=(/'PRESSION    ','PSI_ANO_AVAN','PSPT_ANO_AVA'/)
  LOGICAL, PARAMETER :: LVERBOSE=.TRUE.        ! fichier bavard ou non
  REAL(KIND=JPRB),  PARAMETER :: RA=6371229._JPRB       ! rayon de la terre
  REAL(KIND=JPRB),  PARAMETER :: ZUSRATM=1.E-5_JPRB     ! 1/atmo standard
  REAL(KIND=JPRB),  PARAMETER :: RATM=1.E5_JPRB         ! atmo standard
  REAL(KIND=JPRB),  PARAMETER :: RKAPPA=1._JPRB/3.5_JPRB  ! constante gaz
  REAL(KIND=JPRB),  PARAMETER :: RG=9.81_JPRB           ! accélération gravité
  REAL(KIND=JPRB),  PARAMETER :: RD=287.05_JPRB         ! constante gaz parfait 
  REAL(KIND=JPRB),  PARAMETER :: THZERO=300._JPRB       ! theta zero  
  REAL(KIND=JPRB),  PARAMETER :: RPI=3.14159265358979   ! PI
  REAL(KIND=JPRB)             :: COZERO                 ! parametres de coriolis
  INTEGER, PARAMETER :: NFLEVI=100             ! nombre de level verticaux
  INTEGER, PARAMETER :: NFLEVIT=85             ! nombre de level verticaux
  INTEGER, PARAMETER :: NULOUT=0               ! sortie affichage

END MODULE CONSTANTES
