!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACTKECOEFKH ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
 !-----------------------------------------------------------------------
 ! - INPUT  2D .
 & PTKE, PTENDPTKE, &
 ! - INPUT/OUTPUT 2D
 & PKROV_H)


!**** *ACTKECOEFKH * - Computation of horizontal exchange coefficients
!                      ( for TOUCANS scheme )

!     Sujet.
!     ------
!     - ROUTINE DE CALCUL COEFFICIENTS D'ECHANGE HORIZONTAL TURBULENT

!**   Interface.
!     ----------
!        *CALL* *ACTKECOEFKH*

!-----------------------------------------------------------------------
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!          "APLPAR" CODE.
!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
!     -------------------

! - NOM DES PARAMETRES DE DIMENSIONNEMENT DE LA PHYSIQUE.

! KIDIA      : INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
! KFDIA      : INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
! KLON       : DIMENSION HORIZONTALE DES TABLEAUX.
! KTDIA      : INDICE DE DEPART DES BOUCLES VERTICALES (1 EN GENERAL).
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".

! - NOM DES VARIABLES DE LA PHYSIQUE 
! * INPUT
! - 2D (1:KLEV) .
! PTKE       : TURBULENT KINETIC ENERGY
! PTENDPTKE  : TKE INCREMENT (USED BY pTKE or TOUCANS schemes)

! * INPUT/OUTPUT ARGUMENTS
! - 2D (1:KLEV) .
! PKROV_H    : HORIZONTAL EXCHANGE COEFFICIENT
!-----------------------------------------------------------------------
!     Auteur.
!     -------
!        2011-11, F. Vana

!     Modifications.
!     --------------
!       F. Vana  27-Jan-2012  Phased to CY38

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY2  , ONLY : TSPHY
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMDYN   , ONLY : TDT
USE YOMCT0   , ONLY : LRPLANE

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTDIA 

REAL(KIND=JPRB)   ,INTENT(IN)    :: PTKE(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDPTKE(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKROV_H(KLON,KLEV)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JLON

REAL(KIND=JPRB) :: ZTRDXY2, ZTKE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACTKECOEFKH',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! * Initialization of constants

IF (LRPLANE) THEN
  ZTRDXY2=TDT/(EDELX*EDELY)
ELSE
  CALL ABOR1('3D Turbulence is not yet coded for global geometry')
ENDIF

!     ------------------------------------------------------------------

!   Complete the computation of exchange coefficients by:
!      - multiplication by sqrt(TKE+) containing the TOMs contributions
!      - normalization by dt/dx^2 (dt must be relevant to timestep of dynamics!)
!      - truncate them with respect to stability limits for an explicit
!                             diffusion

!cdir unroll=8
DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZTKE= SQRT(TSPHY*PTENDPTKE(JLON,JLEV)+PTKE(JLON,JLEV))
    PKROV_H(JLON,JLEV)= ZTKE*PKROV_H(JLON,JLEV)
    PKROV_H(JLON,JLEV)= MIN(PKROV_H(JLON,JLEV)*ZTRDXY2,0.5_JPRB)
  ENDDO
ENDDO

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACTKECOEFKH',1,ZHOOK_HANDLE)
END SUBROUTINE ACTKECOEFKH
