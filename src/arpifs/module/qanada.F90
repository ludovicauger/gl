MODULE QANADA

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!**** CD QANADA : donnees issues de la selection geographique
!****    ------
!****  Auteur : VC 08/94, 01/97

!      Modification: C.Soci 02/2012
!****-------------------------------------------------------------------
!     NINSELG : nombre d'OBS. selectionnees par type
!     NIASELG : adresses des OBS. selectionnees
!     RZDSELG : distance aux OBS. selectionnees
!     RZDOROG : diference d'altitude  - fct corr Mesan
!     RZDLSMG : diference mask terre-mer - fct corr Mesan
!     MUTILW  : number of uses in CANARI for each observed parameter

INTEGER(KIND=JPIM),ALLOCATABLE:: NINSELG(:,:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NIASELG(:,:,:)

REAL(KIND=JPRB),ALLOCATABLE:: RZDSELG(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RZDOROG(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RZDLSMG(:,:,:)

INTEGER(KIND=JPIM),ALLOCATABLE:: MUTILW(:)

!****-------------------------------------------------------------------
END MODULE QANADA
