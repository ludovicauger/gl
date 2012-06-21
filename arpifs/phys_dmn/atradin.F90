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

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE PHYFLAG  , ONLY : NDELP    ,NFRSO    ,NFRTH    ,NMU0     ,&
            &NNEB     ,NPRS     ,NPRSF    ,NQ       ,NQICE    ,&
            &NQLI     ,NT
USE PHYFLGM  , ONLY : NAEDES   ,NAELAN   ,NAESEA   ,NAEURB   ,&
            &NALB     ,NEMIS    ,NITM     ,NQO3     ,NQSAT    ,NTS

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KERR


!     LOCAL INTEGER SCALARS
INTEGER_M :: NFRSOC, NFRTHC



KERR=1

IF ( NAEDES == 0 ) RETURN
IF ( NAELAN == 0 ) RETURN
IF ( NAESEA == 0 ) RETURN
IF ( NAEURB == 0 ) RETURN
IF ( NALB == 0 ) RETURN
IF ( NPRS == 0 ) RETURN
IF ( NPRSF == 0 ) RETURN
IF ( NNEB == 0 ) RETURN
IF ( NQO3 == 0 ) RETURN
!     IF ( NCLON.EQ.0 ) RETURN
!     IF ( NSLON.EQ.0 ) RETURN
IF ( NDELP == 0 ) RETURN
IF ( NEMIS == 0 ) RETURN
!     IF ( NGEMU.EQ.0 ) RETURN
IF ( NMU0 == 0 ) RETURN
IF ( NQ == 0 ) RETURN
IF ( NQSAT == 0 ) RETURN
IF ( NQICE == 0 ) RETURN
IF ( NQLI == 0 ) RETURN
IF ( NITM == 0 ) RETURN
IF ( NT == 0 ) RETURN
IF ( NTS == 0 ) RETURN

NFRTH=1
NFRSO=1
NFRTHC=1
NFRSOC=1

KERR=0
RETURN
END SUBROUTINE ATRADIN
