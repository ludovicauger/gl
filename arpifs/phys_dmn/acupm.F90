!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACUPM( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
! ----------------------------------------------------------------------
! - INPUT  2D .
                &PCP, PLHS, PLHV,&
                &PIPOI, PPOID, PUDAL, &
! - INPUT/OUTPUT  1D .
! - INPUT/OUTPUT  2D .
                &PQV,PQI,PQL,PQR,PQS,PQW,PT,PTW, &
                &PFPEVPSL,PFPEVPSN,&
                &PFHP, &
! - LOCK ARGUMENTS .
                &CDLOCK)
! **** *ACUPM * - UPDATE INTERNAL STATE AFTER MICROPHYSICS
! **   Interface.
!      ----------
! *CALL* *ACUPM*
! ----------------------------------------------------------------------
! - INPUT ARGUMENTS
! -------------------

! - DIMENSIONING PARAMETERS FOR PHYSICS

! KIDIA      : INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
! KFDIA      : INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
! KLON       : DIMENSION HORIZONTALE DES TABLEAUX.
! KTDIA      : INDICE DE DEPART DES BOUCLES VERTICALES (NIVEL DU SOMMET
!            : DU NUAGE).
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".


! - PHYSICAL VARIABLES

! - 2D (1:KLEV) .
! PCP
! PLHS
! PLHV
! PIPOI     : g*dt/delta p
! PPOID     : delta p/g*dt
! PUDAL
! 
! - 2D FLUXES (0:KLEV) .
! PFPEVPSL
! PFPEVPSN
!
! ----------------------------------------------------------------------
! -   OUTPUT ARGUMENTS (I/O because initialized to zero in aplpar)
!     ----------------
! - 1D
! ----------------------------------------------------------------------
! -   INPUT/OUTPUT ARGUMENTS (I/O because update here)
!     ----------------------
! - 2D (1:KLEV)
! PQV
! PQI
! PQL
! PQR
! PQS
! PQW
! PT
! PTW
! 
! - 2D FLUXES (0:KLEV)
! PFHP
! ----------------------------------------------------------------------
!     Author.
!     -------
!     01-2006, L. Gerard 

!     Modifications.
!     --------------
! ----------------------------------------------------------------------

USE PARKIND1 , ONLY: JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMPHY   , ONLY : LCDDEVPRO
USE YOMPHY0  , ONLY : GDDEVF

IMPLICIT NONE

! ----------------------------------------------------------------------
! SUBROUTINE ARGUMENTS
INTEGER(KIND=JPIM) :: KFDIA
INTEGER(KIND=JPIM) :: KIDIA
INTEGER(KIND=JPIM) :: KLEV
INTEGER(KIND=JPIM) :: KLON
INTEGER(KIND=JPIM) :: KTDIA

CHARACTER (LEN=5) :: CDLOCK

REAL(KIND=JPRB) ,INTENT(IN) :: PCP(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PLHS(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PLHV(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PIPOI(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PPOID(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PUDAL(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PFPEVPSL(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PFPEVPSN(KLON,0:KLEV)
! - INPUT/OUTPUT  1D .
! - INPUT/OUTPUT  2D .
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQV(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQI(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQL(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQR(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQS(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQW(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PT(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PTW(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFHP(KLON,0:KLEV)

! ----------------------------------------------------------------------
! LOCALS
INTEGER (KIND=JPIM) :: JLEV, JLON
REAL(KIND=JPRB)  :: ZDDEVC
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! ----------------------------------------------------------------------
#include "abor1.intfb.h"
! ----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACUPM',0,ZHOOK_HANDLE)

!     CHECK RELIABILITY OF INPUT ARGUMENTS.
IF(CDLOCK /= 'ACUPM') THEN
  WRITE(0,*) 'CDLOCK=',CDLOCK
  CALL ABOR1('ACUPM BAD NUMBER OF ARGUMENTS!')
ENDIF
! *
! ------------------------------------------------------------------
!     I - INITIALISATIONS
!

! EFFECT OF GDDEVF on INITIAL DD T-PROFILE:
IF (LCDDEVPRO) THEN
   ZDDEVC=1.0_JPRB-GDDEVF
ELSE
   ZDDEVC=0.0_JPRB
ENDIF

! ------------------------------------------------------------------
!     II - CALCULATIONS

PFHP(:,KTDIA-1)=0._JPRB

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    !
    !  ------------------------------------------------------------
    !   COMPUTE THE TEMPERATURE HEAT FLUX FOR DOWNDRAUGHT CLOSURE
    !  ------------------------------------------------------------
    !
    PFHP(JLON,JLEV)= PFHP(JLON,JLEV-1) + ( &
      &  PLHV(JLON,JLEV)*(PFPEVPSL(JLON,JLEV)-PFPEVPSL(JLON,JLEV-1)) &
      & +PLHS(JLON,JLEV)*(PFPEVPSN(JLON,JLEV)-PFPEVPSN(JLON,JLEV-1)) )

! Effect of 1-gddevf on profile
! if PFHP is bigger at level l than l-1, there is residual cooling of layer l

    PT(JLON,JLEV)= PT(JLON,JLEV)-ZDDEVC*(PIPOI(JLON,JLEV)/PCP(JLON,JLEV))*&
      &(PFHP(JLON,JLEV)-PFHP(JLON,JLEV-1))
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('ACUPM',1,ZHOOK_HANDLE)
END SUBROUTINE ACUPM
