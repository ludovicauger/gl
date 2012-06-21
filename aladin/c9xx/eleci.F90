SUBROUTINE ELECI (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG     ,NDLON    ,NDGUNG    ,NDGUXG    ,NDLUNG    ,NDLUXG

#ifdef DOC
!**** *ELECI*

!     PURPOSE
!     -------
!     Read grid-point field (C+I+E) with FACILE
!     Extract the C+I zone into PS

!**   INTERFACE
!     ---------

!     CALL ELECI (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)
!    Arguments : KREP   (Sortie) ==> Code-reponse de FACILE
!                KNUM   (Entree) ==> Numero de l'unite logique;
!                CDPREF (Entree) ==> Prefixe eventuel du nom d'article;
!                KNIVAU (Entree) ==> Niveau vertical eventuel;
!                CDSUFF (Entree) ==> Suffixe eventuel du nom d'article;
!    ( Tableau ) PS     (Sortie) ==> Valeurs REELLES du champ sur C+I
!c
!c !!! not yet used: KULOUT
!c
!                KULOUT (Entree) ==> Std output file unit

!     METHOD
!     ------

!     EXTERNALS
!     ---------
!     FACILE

!     AUTHORS
!     -------
!     L. Gerard 4/06/1997
!    R. El Khatib : 01-12-06 Cleaning sm variables

!     MODIFICATIONS
!     -------------
#endif
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!---------------------------------------------------------------------
! INCLUDES
!---------------------------------------------------------------------
!---------------------------------------------------------------------
! ARGUMENTS
!---------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KREP ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNUM ! UNDETERMINED INTENT
CHARACTER                        :: CDPREF*(*) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNIVAU ! UNDETERMINED INTENT
CHARACTER                        :: CDSUFF*(*) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PS((NDLUXG-NDLUNG+1)*(NDGUXG-NDGUNG+1)) 
INTEGER(KIND=JPIM)               :: KULOUT ! Argument NOT used
!---------------------------------------------------------------------
! LOCALS
!---------------------------------------------------------------------
REAL(KIND=JPRB) :: ZEXT(NDGLG*NDLON)
LOGICAL :: LLCOSP

INTEGER(KIND=JPIM) :: INC, INDEX1, INDEX2, INX, INY, ISHFT, JX, JY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELECI',0,ZHOOK_HANDLE)
LLCOSP=.FALSE.
CALL FACILE(KREP,KNUM,CDPREF,KNIVAU,CDSUFF,ZEXT,LLCOSP)
if (KREP /= 0 .AND. LHOOK) CALL DR_HOOK('ELECI',1,ZHOOK_HANDLE)
if (KREP /= 0) RETURN
!c
!c maybe check that the original field is in C+I+E:
!c should  call echien? to check KDOM=INIP(2)
!c
!c I am not convinced by the separation of ishft:
!c      anyway it is normally 0
ISHFT=NDLUNG-1
INC=NDLON
INY=NDGUXG-NDGUNG+1
INX=NDLUXG-NDLUNG+1
! extract C+I zone:
INDEX1=0
INDEX2=0
DO JY= 1, INY
  DO JX= 1, INX
    PS(JX+INDEX1)=ZEXT(JX+ISHFT+INDEX2)
  ENDDO
  INDEX1= INDEX1+INX
  INDEX2= INDEX2+INC
ENDDO
IF (LHOOK) CALL DR_HOOK('ELECI',1,ZHOOK_HANDLE)
END SUBROUTINE ELECI
