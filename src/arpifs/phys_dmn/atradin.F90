!OPTIONS XOPT(NOEVAL)
!-----------------------------------------------------------------------
SUBROUTINE ATRADIN ( KERR )
!-----------------------------------------------------------------------

!**** *ATRADIN* - CONTROLE DE L'INITIALISATION DES VARIABLES DE RADINT.

!     Sujet.
!     ------
!       - VERIFICATION DE L'INITIALISATION DES ENTREES NECESSAIRES
!             AU BON DEROULEMENT DES CALCULS DE LA ROUTINE RADINT
!             ( FLAGS  Nxxxxxx  POSITIONNES A UN ? ).
!         INITIALISATION A 1 DES FLAGS  Nxxxxxx CORRESPONDANT
!             AUX SORTIES DE LA ROUTINE RADINT.
!       - INITIALIZATION CONTROL OF RADINT INPUT VARIABLES
!             ( Nxxxxxx INPUT FLAGS SET TO ONE ? ).
!         SET UP TO 1 OF Nxxxxxx FLAGS ASSOCIATED WITH
!             RADINT OUTPUT VARIABLES.

!**   Interface.
!     ----------
!        *CALL* *ATRADIN (KERR)*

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

! COMMON/PHYFLAG/
! COMMON/PHYFLGM/

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!        94-01, M. Deque.

!     Modifications.
!     --------------
!        94-09, Ph. Dandin - Passage de l'ozone dans FMR.
!        94-11, Ph. Dandin - Passage des aerosols.
!        95-04, Ph. Dandin - Albedos diffus/direct.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PHYFLAG  , ONLY : NDELP    ,NFRSO    ,NFRTH    ,NMU0     ,&
 & NNEB     ,NPRS     ,NPRSF    ,NQ       ,NQICE    ,&
 & NQLI     ,NT  
USE PHYFLGM  , ONLY : NAEDES   ,NAELAN   ,NAESEA   ,NAEURB   ,&
 & NALB     ,NEMIS    ,NITM     ,NQO3     ,NQSAT    ,NTS  

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)   :: KERR 
INTEGER(KIND=JPIM) :: I_NFRSOC, I_NFRTHC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ATRADIN',0,ZHOOK_HANDLE)
KERR=1

IF ( NAEDES == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NAEDES == 0 ) RETURN
IF ( NAELAN == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NAELAN == 0 ) RETURN
IF ( NAESEA == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NAESEA == 0 ) RETURN
IF ( NAEURB == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NAEURB == 0 ) RETURN
IF ( NALB == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NALB == 0 ) RETURN
IF ( NPRS == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NPRS == 0 ) RETURN
IF ( NPRSF == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NPRSF == 0 ) RETURN
IF ( NNEB == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NNEB == 0 ) RETURN
IF ( NQO3 == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NQO3 == 0 ) RETURN
!     IF ( NCLON.EQ.0 ) RETURN
!     IF ( NSLON.EQ.0 ) RETURN
IF ( NDELP == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NDELP == 0 ) RETURN
IF ( NEMIS == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NEMIS == 0 ) RETURN
!     IF ( NGEMU.EQ.0 ) RETURN
IF ( NMU0 == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NMU0 == 0 ) RETURN
IF ( NQ == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NQ == 0 ) RETURN
IF ( NQSAT == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NQSAT == 0 ) RETURN
IF ( NQICE == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NQICE == 0 ) RETURN
IF ( NQLI == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NQLI == 0 ) RETURN
IF ( NITM == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NITM == 0 ) RETURN
IF ( NT == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NT == 0 ) RETURN
IF ( NTS == 0  .AND. LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
IF ( NTS == 0 ) RETURN

NFRTH=1
NFRSO=1
I_NFRTHC=1
I_NFRSOC=1

KERR=0
IF (LHOOK) CALL DR_HOOK('ATRADIN',1,ZHOOK_HANDLE)
END SUBROUTINE ATRADIN
