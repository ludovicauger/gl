MODULE DEBUG_MOD
  !
  ! Version 2005.1118 by JD GRIL
  !
#include "mykind.h"
  USE PARKIND1, ONLY : JPIM, JPRB
  !
  ! si mode debug - si stderr est defini alors on utilise cette sortie (avec possibilite de "a.out 2> debug_log")
  !                           - sinon on utilise stdout (valeur 6)
  ! sinon on redirige les sorties debug vers peripherique "null" 
  !
CONTAINS

  FUNCTION FREE_FILEID(DEB,FIN) RESULT(OUD)
    INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL                   :: DEB,FIN
    INTEGER(KIND=JPIM)                                       :: OUD
    ! renvoie le premier identificateur libre entre DEB et FIN
    INTEGER (KIND=JPIM)                            :: I,TD,TF
    LOGICAL                                        :: LOP
    IF (.NOT.PRESENT(DEB)) THEN
       TD=0_JPIM
    ELSE
       TD=MAX(DEB,0_JPIM)
    END IF
    IF (.NOT.PRESENT(FIN)) THEN
       TF=99_JPIM
    ELSE
       TF=MIN(FIN,99_JPIM)
    END IF
    boucle : DO I=TD,TF
       INQUIRE(UNIT=I,OPENED=LOP)
       IF (.NOT.LOP) EXIT boucle
    END DO boucle
    IF (I==100_JPIM) I=-1_JPIM
    OUD=I
  END FUNCTION FREE_FILEID

  FUNCTION OPEN_DEBUG(LDBG) RESULT(OUD)
    LOGICAL, INTENT(IN)                                      :: LDBG
    INTEGER(KIND=JPIM)                                       :: OUD
    ! -si LDBG est vrai alors cherche stderr comme identificateur de fichier pour le mode debug
    !  (a default utilise stdout qui est un standard de F90)
    ! -sinon redirige les sorties vers "/dev/null"
    INTEGER(KIND=JPIM)                             :: I
    CHARACTER (LEN=80_JPIM)                        :: NA      
    IF (LDBG) THEN
       DO I=0_JPIM,5_JPIM
          NA=""
          INQUIRE(UNIT=I,NAME=NA)
          IF (NA=="stderr") EXIT
       END DO
       OUD=I
    ELSE
       INQUIRE(FILE="/dev/null",NUMBER=OUD)
       IF (OUD<0_JPIM) OUD=FREE_FILEID(1_JPIM)
       IF (OUD>0_JPIM) OPEN(UNIT=OUD,FILE="/dev/null")
    END IF
  END FUNCTION OPEN_DEBUG

  FUNCTION CLOSE_DEBUG() RESULT(IOSTATUS)
    INTEGER(KIND=JPIM)                                       :: IOSTATUS
    ! - ferme "/dev/null" s'il a ete ouvert, le code erreur est alors celui de close (>0 ou 0 si ok)
    ! - ne ferme pas les entrees sorties standard (stderr,stdout) et
    ! renvoie -1 si elles etaient ouvertes pour le mode debug
    LOGICAL                                        :: LOP
    IOSTATUS=-1_JPIM
    INQUIRE(FILE="/dev/null",OPENED=LOP,NUMBER=IND)
    IF (LOP) CLOSE(IND,IOSTAT=IOSTATUS)
  END FUNCTION CLOSE_DEBUG

END MODULE DEBUG_MOD
