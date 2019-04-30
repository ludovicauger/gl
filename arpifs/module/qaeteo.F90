MODULE QAETEO

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARDIMO, ONLY : JPNOTP
USE QAPASS, ONLY : JPNVS
USE VARNO_MODULE, ONLY : NVNUMAX

IMPLICIT NONE

SAVE

!--------------------------------------------------------------------
!  QAETEO : comdeck  contenant  les tableaux  des ecarts-types
!  ------   d'erreurs d'observation

!  Auteur : Ph. Caille   03/91
!  modif  : LG 03/00   - obs error for snow quantity added(JPEOPO=6)
!--------------------------------------------------------------------
!   JPEOTO : nombre de sous-types d'observations (egal au maximum
!            des nombres de sous-types pour chaque type d'obs.)
!   ECTERO : ecart-types d'erreur d'observation, ranges par types
!            d'observations, sous-types d'observations, parametres
!            et niveaux de pression
!
! ECTERO( ww , xx , yy , zz )
!   ww : obstype ( NSYNOP, NAIREP, etc... )
!   xx : sous-type d'observation ( SYNOP, SYNOP de montagne
!                creation sol, etc... )
!   yy : varno 
!   zz : nombre de niveaux pression standard pour lesquels
!                les ecart-types d'erreur d'obs. sont disponibles.
!--------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: JPEOTO=5

REAL(KIND=JPRB) :: ECTERO(JPNOTP,JPEOTO,NVNUMAX,JPNVS)

END MODULE QAETEO
