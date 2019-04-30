MODULE QAKEKI

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!-----------------------------------------------------------------------
!  CD QAKEKI : Positions  des divers codes  qualite  particuliers
!  ---------   dans les codes qualite parametre
!  Auteur                : Ph. Caille  05/90
!  Derniere modification : Ph. Caille  05/96
!                          F.Taillefer 02/01  ajout NCUSN
!-----------------------------------------------------------------------

!  Code qualite base de donnees      NCMRDFL
!  ----------------------------
!    nom de la var.     bit       signification
!        NDBCVF          3      forcage

!  Code qualite parametre            MDBFLG
!  ----------------------
!    nom de la var.     bit       signification
!        NFLFINAL         1-4     code final analyse    (=0)
!        NFLFG            1-4     code controle ebauche (=4)
!        NFLDEPAR         1-4     code controle coherence spatiale (=8)
!        NFLBLACK         1-4     code liste noire (=16)
!        NFLCAN           1       code analyse canari (utilisation) (=21 1 seul bit utilise)
!    bit1=correct  bit2=probablement correct 
!    bit3=probablement incorrect bit4=incorrect

!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: NDBCVF

INTEGER(KIND=JPIM) :: NFLFINAL
INTEGER(KIND=JPIM) :: NFLFG   
INTEGER(KIND=JPIM) :: NFLDEPAR
INTEGER(KIND=JPIM) :: NFLBLACK
INTEGER(KIND=JPIM) :: NFLCAN    ! 1! bit utilisé initialisé à 21 directement

END MODULE QAKEKI
