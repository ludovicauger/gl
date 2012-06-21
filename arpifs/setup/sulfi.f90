SUBROUTINE SULFI(KULNAM,KULOUT,KNMAX,KNCMAX,PSTRET,LDIMST,KNIMES,KFACTD,KFACTR)


#include "tsmbkind.h"

USE YOMCT0B  , ONLY : LECMWF
USE YOMLFI   , ONLY : NIMES    ,NFACTD   ,NFACTR   ,LIMST    ,&
            &LOPDIL   ,LOPROT

#ifdef DOC

!**** *SULFI* - Routine to initialize characteristics for LFI files
!               (designed for rotation and contraction/dilatation matrixes)
!               Sous-programme de definition de quelques caracteristiques
!               des fichiers LFI (prevu pour les matrices de contraction,
!               dilatation ou rotation); a appeler avant l'ouverture

!     Purpose / But
!     -------------
!           Read namelist NAMLFI / Lit et verifie la namelist NAMLFI

!**   Interface
!     ---------
!        *CALL* *SULFI(...)*

!        Explicit arguments / Arguments explicites :
!        -------------------------------------------
! input / entree :
!              KULNAM   :  Logical unit for namelists
!                          Numero d'unite logique pour la lecture des namelists
!              KULOUT   :  Logical unit for output
!                          Numero d'unite logique pour les impressions
!              KNMAX    :  Lower truncation
!              KNCMAX   :  Upper truncation
!              PSTRET   :  Stretching coefficient
! output / sortie :
!              LDIMST   :  Option for printing statistics
!                          Option d'impression de statistiques d'utilisation
!                            a la fermeture du fichier
!              KNIMES   :  Level for messages
!                          Niveau de messagerie attribue au fichier
!              KFACTD   :  Factor to enhance I/O on contr./dilat. matrixes
!                          Facteur multiplicatif attribue aux matrices de
!                            contraction et dilatation (pour accelerer les E/S)
!              KFACTR   :  Factor to enhance I/O on rotation matrix
!                          Facteur multiplicatif attribue a la matrice de
!                            rotation (pour accelerer les E/S)

!        Implicit arguments / Arguments implicites :
!        -------------------------------------------
!              Namelist NAMLFI (INPUT)
!              Comdeck YOMLFI (OUTPUT) :
!               LOPDIL  :  Only one OPEN/CLOSE for contr./dilat. matrix files
!                          Option permettant de n'ouvrir/fermer qu'une fois
!                          les fichiers contenant les matrices de dilatation
!                          et de contraction
!               LOPROT  :  Only one OPEN/CLOSE for rotation matrix file
!                          Option permettant de n'ouvrir/fermer qu'une fois
!                          le fichier contenant la matrice de rotation

!     Reference
!     ---------
!        Note de travail ARPEGE n12 et additifs

!     Author / Auteur
!     ---------------
!        D. Giard  *METEO-FRANCE*

!     Modifications
!     -------------
!        Original    : 92-12-08
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        D. Giard    : 94-07-26  separate factors for dilatation and rotation
!                                one or several OPEN/CLOSE of matrix files
!        K. YESSAD   : 99-04-13  adequate defaults for NFACTD and NFACTR
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN)  :: KULNAM
INTEGER_M,INTENT(IN)  :: KULOUT
INTEGER_M,INTENT(IN)  :: KNMAX
INTEGER_M,INTENT(IN)  :: KNCMAX
REAL_B,INTENT(IN)     :: PSTRET
LOGICAL,INTENT(OUT)   :: LDIMST
INTEGER_M,INTENT(OUT) :: KNIMES
INTEGER_M,INTENT(OUT) :: KFACTD
INTEGER_M,INTENT(OUT) :: KFACTR


#include "namlfi.h"

!     ------------------------------------------------------------------

!        1.  Default values / Valeurs par defaut
!        ---------------------------------------

!        1.1 Set implicit default values

! Impressions de statiststiques a la fermeture/statistics prints when closing
LIMST = .FALSE.
! Impressions de quelques lignes a l'ouverture et a la fermeture
! some prints when opening or closing
! (0 : erreurs fatales/fatal errors  ; 2 : bavardages/chatch)
NIMES = 1
! Facteur de granularite/Granularity factor
CALL SUFRAG(KNMAX,KNCMAX,PSTRET,NFACTD,NFACTR)
! Ouvertures et fermetures non regroupees/ungrouped openings and closures
LOPDIL = .FALSE.
LOPROT = .FALSE.

!        1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
ELSE
ENDIF

! ------------------------------------------------------------------

!*       2.  Read NAMLFI / Lecture de NAMLFI
!        -----------------------------------

CALL POSNAM(KULNAM,'NAMLFI')
READ(KULNAM,NAMLFI)

! ------------------------------------------------------------------

!*       3.  Verifications/checkings
!        ---------------------------

WRITE(UNIT=KULOUT,FMT='(/,'' NAMELIST NAMLFI'')')
IF (NIMES < 0.OR.NIMES > 2) THEN
  WRITE(KULOUT,'(A)')' !! NIMES = 0, 1 OR 2 ; RESET TO 1 !!'
  NIMES = 1
ENDIF
IF (NFACTD < 1) THEN
  WRITE(KULOUT,'(A)')' !! WHEN NFACTD < 1 ; RESET TO 1 !!'
  NFACTD = 1
ENDIF
IF (NFACTR < 1) THEN
  WRITE(KULOUT,'(A)')' !! WHEN NFACTR < 1 ; RESET TO 1 !!'
  NFACTR = 1
ENDIF
WRITE(UNIT=KULOUT,FMT=&
  &'(''   NFACTD ='',I3,''   NFACTR ='',I3,''   LOPDIL ='',L2,&
  &''   LOPROT ='',L2,''   LIMST ='',L2,''   NIMES ='',I3,/)')&
  &NFACTD,NFACTR,LOPDIL,LOPROT,LIMST,NIMES

! ------------------------------------------------------------------

!*       4.  End / Fin
!        -------------

LDIMST = LIMST
KNIMES = NIMES
KFACTD = NFACTD
KFACTR = NFACTR

! ------------------------------------------------------------------

RETURN
END SUBROUTINE SULFI
