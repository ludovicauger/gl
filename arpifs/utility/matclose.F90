SUBROUTINE MATCLOSE(KLEV)


#include "tsmbkind.h"

USE YOMLFI   , ONLY : LOPDIL   ,LOPROT
USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULCONT  ,NULROTC
USE YOMCT0   , ONLY : NCONF    ,N2DINI
USE YOMGEM   , ONLY : NSTTYP   ,RSTRET
USE YOMNMIA  , ONLY : LTRANS   ,LNOINI

#ifdef DOC

!**** *MATCLOSE* - Routine to close rotation or contraction/dilatation matrixes
!                  Sous-programme de fermeture des matrices de rotation ou de
!                  contraction et dilatation; controle du niveau du programme

!     Purpose / But
!     -------------
!           Close MATROTC, MATCONT, MATDILA / Ferme MATROTC, MATCONT, MATDILA

!**   Interface
!     ---------
!        *CALL* *MATCLOSE(KLEV)*

!        Explicit arguments / Arguments explicites :
!        -----------------------------------------
!            KLEV : level of the call in the job
!                   niveau du programme ou la fermeture est demandee
!                     1 -> CNT3 : fin de l'initialisation
!                     2 -> CNT0 : fin du job

!        Implicit arguments / Arguments implicites :  None / Aucun
!        -----------------------------------------


!     Externals / Sous-programmes appeles
!     -----------------------------------
!        LFIFER

!     Reference
!     ---------
!        Note de travail ARPEGE n12 et additifs

!     Author / Auteur
!     ---------------
!        D. Giard  *METEO-FRANCE*

!     Modifications
!     -------------
!        Original    : 94-07-26

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV



!     LOCAL INTEGER SCALARS
INTEGER_M :: IOS, IREP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLD, LLDIL, LLEX, LLOP, LLR, LLROT


!     ------------------------------------------------------------------

!*       1.  Checking / Conditions de fermeture
!        --------------------------------------


! matrice de rotation utilisee
LLROT = NSTTYP /= 1.AND.&
  &( .NOT.(LNOINI.OR.LTRANS) .OR.&
&((NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.NCONF == 421.OR.&
  &NCONF == 521.OR.NCONF == 621.OR.NCONF == 821).AND.N2DINI == 1) )

! matrices de contraction / dilatation utilisees
LLDIL = ABS(RSTRET-_ONE_) >= 1.E-14_JPRB .AND.&
  &( .NOT.(LNOINI.OR.LTRANS) .OR.&
&((NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.NCONF == 421.OR.&
  &NCONF == 521.OR.NCONF == 621.OR.NCONF == 821).AND.N2DINI == 1) )

IF (LLROT .OR. LLDIL) THEN

!     ------------------------------------------------------------------

!*       2.  Closing MATROTC / Fermeture de la matrice de rotation
!        ---------------------------------------------------------


! fermeture au niveau 1 en configuration 1, au niveau 2 sinon
  LLR = NCONF == 1
  IF ( LLROT .AND. LOPROT .AND.&
   &((KLEV == 1.AND.LLR) .OR. (KLEV == 2.AND..NOT.LLR)) ) THEN
    CALL LFIFER(IREP,NULROTC,'UNKNOWN')
    WRITE(NULOUT,'(A)')&
     &' FERMETURE DE LA MATRICE DE ROTATION / MATROTC CLOSED'
  ENDIF

!     ------------------------------------------------------------------

!*       3.  Closing MATDILA, MATCONT / Fermeture de MATDILA et MATCONT
!        --------------------------------------------------------------


! fermeture au niveau 1 en configuration 1, au niveau 2 sinon
  LLD = NCONF == 1
  IF ( LLDIL .AND. LOPDIL .AND.&
   &((KLEV == 1.AND.LLD) .OR. (KLEV == 2.AND..NOT.LLD)) ) THEN
    CALL LFIFER(IREP,NULDILA,'UNKNOWN')
    WRITE(NULOUT,'(A)')&
     &' FERMETURE DE LA MATRICE DE DILATATION / MATDILA CLOSED'
    CALL LFIFER(IREP,NULCONT,'UNKNOWN')
    WRITE(NULOUT,'(A)')&
     &' FERMETURE DE LA MATRICE DE CONTRACTION / MATCONT CLOSED'
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.  Caution / Verifications
!        ---------------------------


! au dernier niveau, verification de la fermeture effective des fichiers
IF (KLEV == 2) THEN

  INQUIRE(FILE='MATROTC',IOSTAT=IOS,EXIST=LLEX,OPENED=LLOP)
  IF (IOS == 0.AND.LLEX.AND.LLOP) THEN
    CALL LFIFER(IREP,NULROTC,'UNKNOWN')
    WRITE(NULOUT,'(A)')&
     &'FERMETURE TARDIVE DE LA MATRICE DE ROTATION / CLOSE MATROTC !'
  ENDIF

  INQUIRE(FILE='MATDILA',IOSTAT=IOS,EXIST=LLEX,OPENED=LLOP)
  IF (IOS == 0.AND.LLEX.AND.LLOP) THEN
    CALL LFIFER(IREP,NULDILA,'UNKNOWN')
    WRITE(NULOUT,'(A)')&
     &'FERMETURE TARDIVE DE LA MATRICE DE DILATATION / CLOSE MATDILA !'
  ENDIF

  INQUIRE(FILE='MATCONT',IOSTAT=IOS,EXIST=LLEX,OPENED=LLOP)
  IF (IOS == 0.AND.LLEX.AND.LLOP) THEN
    CALL LFIFER(IREP,NULCONT,'UNKNOWN')
    WRITE(NULOUT,'(A)')&
     &'FERMETURE TARDIVE DE LA MATRICE DE CONTRACTION / CLOSE MATCONT !'
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE MATCLOSE
