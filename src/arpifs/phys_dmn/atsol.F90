!OPTIONS XOPT(NOEVAL)
!-----------------------------------------------------------------------
SUBROUTINE ATSOL ( KERR )
!-----------------------------------------------------------------------

!**** *ATSOL* - CONTROLE DE L'INITIALISATION DES VARIABLES D'ACSOL.

!     Sujet.
!     ------
!       - VERIFICATION DE L'INITIALISATION DES ENTREES NECESSAIRES
!             AU BON DEROULEMENT DES CALCULS DE LA ROUTINE ACSOL
!             ( FLAGS  Nxxxxxx  POSITIONNES A UN ? ).
!         INITIALISATION A 1 DES FLAGS  Nxxxxxx CORRESPONDANT
!             AUX SORTIES DE LA ROUTINE ACCLS.
!       - INITIALIZATION CONTROL OF ACCLS INPUT VARIABLES
!             ( Nxxxxxx INPUT FLAGS SET TO ONE ? ).
!         SET UP TO 1 OF Nxxxxxx FLAGS ASSOCIATED WITH
!             ACCLS OUTPUT VARIABLES.

!**   Interface.
!     ----------
!        *CALL* *ATSOL (KERR)*

!-----------------------------------------------------------------------

! -   ARGUMENTS DE SORTIE.
!     --------------------

!     KERR : INDICATEUR BINAIRE DE VARIABLE NON INITIALISEE.
!            ( PROBLEME SI KERR=1 ...)
!            BINARY INDICATOR OF UNINITIALIZED VARIABLE.
!            ( PROBLEM IF KERR=1 ...)

!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/PHYFLAG/
! COMMON/PHYFLGM/

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-12, J. Noilhan.

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY   , ONLY : LSNV
USE PHYFLGM  , ONLY : NARG     ,NCG      ,NCN      ,NCT      ,&
 & NC1      ,NC2      ,NC3      ,ND2      ,NGETRL   ,&
 & NGZ0F    ,NGZ0RLF  ,NITM     ,NIVEG    ,NNEIJG   ,&
 & NNEIJV   ,NRHONS   ,NSAB     ,NSNS     ,NVEG0    ,&
 & NWFC     ,NWP      ,NWPMX    ,NWS      ,NWSEQ    ,&
 & NWSMX    ,NWWILT  

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)   :: KERR 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ATSOL',0,ZHOOK_HANDLE)
IF ( LSNV ) THEN
  IF ( NGETRL == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
  IF ( NGETRL == 0 ) RETURN
  IF ( NGZ0F == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
  IF ( NGZ0F == 0 ) RETURN
  IF ( NGZ0RLF == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
  IF ( NGZ0RLF == 0 ) RETURN
  IF ( NRHONS == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
  IF ( NRHONS == 0 ) RETURN
  IF ( NSNS == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
  IF ( NSNS == 0 ) RETURN
ENDIF

IF ( NARG == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( NARG == 0 ) RETURN
IF ( ND2 == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( ND2 == 0 ) RETURN
IF ( NITM == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( NITM == 0 ) RETURN
IF ( NIVEG == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( NIVEG == 0 ) RETURN
IF ( NSAB == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( NSAB == 0 ) RETURN
IF ( NVEG0 == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( NVEG0 == 0 ) RETURN
IF ( NWP == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( NWP == 0 ) RETURN
IF ( NWS == 0  .AND. LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
IF ( NWS == 0 ) RETURN

IF ( LSNV ) THEN
  NCN=1
  NNEIJG=1
  NNEIJV=1
ENDIF

NC1=1
NC2=1
NC3=1
NCG=1
NCT=1
NWFC=1
NWPMX=1
NWSEQ=1
NWSMX=1
NWWILT=1

KERR=0
IF (LHOOK) CALL DR_HOOK('ATSOL',1,ZHOOK_HANDLE)
END SUBROUTINE ATSOL
