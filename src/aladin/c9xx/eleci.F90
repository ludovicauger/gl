SUBROUTINE ELECI(YDDIM,KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!---------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!---------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(IN)          :: YDDIM
INTEGER(KIND=JPIM),INTENT(OUT)   :: KREP
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUM
CHARACTER,INTENT(IN)             :: CDPREF*(*)
INTEGER(KIND=JPIM),INTENT(IN)    :: KNIVAU
CHARACTER,INTENT(IN)             :: CDSUFF*(*)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PS((YDDIM%NDLUXG-YDDIM%NDLUNG+1)*(YDDIM%NDGUXG-YDDIM%NDGUNG+1)) 
INTEGER(KIND=JPIM)               :: KULOUT ! Argument NOT used

!---------------------------------------------------------------------

REAL(KIND=JPRB) :: ZEXT(YDDIM%NDGLG*YDDIM%NDLON)
LOGICAL :: LLCOSP

INTEGER(KIND=JPIM) :: INC, INDEX1, INDEX2, INX, INY, ISHFT, JX, JY, IREP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELECI',0,ZHOOK_HANDLE)

ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDLON=>YDDIM%NDLON, NDGUNG=>YDDIM%NDGUNG, &
  & NDGUXG=>YDDIM%NDGUXG, NDLUNG=>YDDIM%NDLUNG, NDLUXG=>YDDIM%NDLUXG )
!---------------------------------------------------------------------

LLCOSP=.FALSE.
CALL FACILE(IREP,KNUM,CDPREF,KNIVAU,CDSUFF,ZEXT,LLCOSP)
KREP=IREP

!c maybe check that the original field is in C+I+E:
!c should  call echien? to check KDOM=INIP(2)

!c I am not convinced by the separation of ishft:
!c      anyway it is normally 0
IF (IREP == 0) THEN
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
ENDIF

!---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ELECI',1,ZHOOK_HANDLE)
END SUBROUTINE ELECI
