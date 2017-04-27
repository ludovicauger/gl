SUBROUTINE ACCORRNEG ( YDPHY2,KIDIA,KFDIA,KLON,KTDIA,KLEV,&
!-----------------------------------------------------------------------
! - INPUT  2D .
&PDELP,PPSI,&
! - OUTPUT 2D .
&PFCORR)

!**** *ACCORRNEG * - CORRECT NEGATIVE VALUES.

!     Sujet.
!     ------

!**   Interface.
!     ----------
!        *CALL* *ACCORRNEG*
!-----------------------------------------------------------------------

! - PHYSICS DIMENSIONNING PARAMETERS

! KIDIA      : INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
! KFDIA      : INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
! KLON       : DIMENSION HORIZONTALE DES TABLEAUX.
! KTDIA      : INDICE DE DEPART DES BOUCLES VERTICALES (1 EN GENERAL).
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".


! - 2D (1:KLEV) .

! PDELP      : PRESSURE DIFFERENCE OVER THE LAYER

! - 2D (0:KLEV) .

! PFCED      : FLUX OF "CORRECT NEGATIVE VALUES" PROCESS.

!-----------------------------------------------------------------------

!     Method.
!     --------

!     Author.
!     -------
!        2011-06-06, J.M. Piriou.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG
USE YOMPHY2  , ONLY : TPHY2

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TPHY2)        ,INTENT(INOUT):: YDPHY2
INTEGER(KIND=JPIM), INTENT(IN) :: KFDIA
INTEGER(KIND=JPIM), INTENT(IN) :: KIDIA
INTEGER(KIND=JPIM), INTENT(IN) :: KLEV
INTEGER(KIND=JPIM), INTENT(IN) :: KLON
INTEGER(KIND=JPIM), INTENT(IN) :: KTDIA

REAL(KIND=JPRB), INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB), INTENT(INOUT) :: PPSI(KLON,KLEV)
REAL(KIND=JPRB), INTENT(OUT)   :: PFCORR(KLON,0:KLEV)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV,JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACCORRNEG',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YDPHY2%TSPHY)
!-----------------------------------------------------------------------

!-------------------------------------------------
! INITIALIZATION.
!-------------------------------------------------

PFCORR=0._JPRB

!-------------------------------------------------
! CORRECT NEGATIVE VALUES.
!-------------------------------------------------

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    PFCORR(JLON,JLEV)=PFCORR(JLON,JLEV-1)-PDELP(JLON,JLEV)/RG&
      &*(MAX(0._JPRB,PPSI(JLON,JLEV))-PPSI(JLON,JLEV))/TSPHY
    PPSI(JLON,JLEV)=MAX(0._JPRB,PPSI(JLON,JLEV))
  ENDDO
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ACCORRNEG',1,ZHOOK_HANDLE)
END SUBROUTINE ACCORRNEG
