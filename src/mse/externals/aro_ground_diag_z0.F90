SUBROUTINE ARO_GROUND_DIAG_Z0( KBL, KGPCOMP, KLON, KST, KEND, &
     & KDGUNG, KDGUXG,KDLUNG, KDLUXG,&
     & PINDX, PINDY, OSURFEX_KFROM, &
     & PGZ0, PGZ0H)

USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!!****  *AC_GROUND_PARAM*

!!    PURPOSE
!!    -------
!      Get z0; z0h for ALADIN/ALARO with SURFEX
!      Modified ARO_GROUND_DIAG routine to retrieve roughness
!      length at first diagnostic step

!!**  METHOD
!!    ------

!!    EXTERNAL
!!    --------

!!    IMPLICIT ARGUMENTS
!!    ------------------

!!    REFERENCE
!!    ---------

!!    AUTHOR
!!    ------
!!      L. Kraljevic          * Meteo-France *

!!    MODIFICATIONS
!!    -------------
!!      Original    08/2006
!       M. Mile     06/2012 Modified ARO_GROUND_DIAG to get Roughness Length
!-------------------------------------------------------------------------------

!*       0.     DECLARATIONS
!               ------------

USE MODD_SURF_PAR,     ONLY : XUNDEF
USE MODD_CSTS,         ONLY : XG

USE YOMCT0, ONLY : LELAM
USE MODD_SURFEX_ARO, ONLY : YSURFEX_ARO_ALL, YSURFEX_ARO_CUR


IMPLICIT NONE

!*      0.1    declarations of arguments


INTEGER(KIND=JPIM),                 INTENT(IN)  :: KBL       ! NPROMA-packat number
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KGPCOMP
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KLON      ! horizontal dimension
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KST       ! start of physical values
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KEND      ! end of physical values
                                                  ! bottom to top, -1 otherwise
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KDGUNG, KDGUXG,KDLUNG, KDLUXG !dim param
                                                  ! to fill E-Zone
LOGICAL,                 INTENT(IN)  :: OSURFEX_KFROM  ! for communications
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(IN)  :: PINDX     ! x coordinate on the plane
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(IN)  :: PINDY     ! y coordinate on the plane
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(OUT) :: PGZ0      ! rougness lenght for momentum
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(OUT) :: PGZ0H     ! rouhness length for heat

!-------------------------------------------------------------------------------

!*      0.2    declarations of local variables
!              -------------------------------
INTEGER :: JI, II   ! loop counter

!* Other real variables
!  -----------------------
REAL :: ZDGUN            ! y dimension of C+I+E zone
REAL :: ZDGUX            ! y dimension of C+I zone
REAL :: ZDLUN            ! x dimension of C+I+E zone
REAL :: ZDLUX            ! x dimension of C+I zone

REAL, DIMENSION(KLON)    :: ZEMASK  ! E-zone mask

!-------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARO_GROUND_DIAG_Z0',0,ZHOOK_HANDLE)

YSURFEX_ARO_CUR => YSURFEX_ARO_ALL (KBL)

! Z0;Z0H from ISBA
DO II=1,YSURFEX_ARO_CUR%U%NSIZE_NATURE

PGZ0  (YSURFEX_ARO_CUR%U%NR_NATURE(II)) = YSURFEX_ARO_CUR%IM%I%XZ0(II,1)
PGZ0H (YSURFEX_ARO_CUR%U%NR_NATURE(II)) = YSURFEX_ARO_CUR%IM%I%XZ0(II,1)* 0.1_JPRB

ENDDO

! ADD CLIM Z0;Z0H at TEB points
DO II=1,YSURFEX_ARO_CUR%U%NSIZE_TOWN

PGZ0  (YSURFEX_ARO_CUR%U%NR_TOWN(II)) = 1.5_JPRB
PGZ0H (YSURFEX_ARO_CUR%U%NR_TOWN(II)) = 0.15_JPRB

ENDDO

! ADD CLIM Z0;Z0H at SEA points
DO II=1,YSURFEX_ARO_CUR%U%NSIZE_SEA

PGZ0  (YSURFEX_ARO_CUR%U%NR_SEA(II)) = .001_JPRB
PGZ0H (YSURFEX_ARO_CUR%U%NR_SEA(II)) = .001_JPRB

ENDDO

! ADD CLIM Z0;Z0H at INLAND WATER points
DO II=1,YSURFEX_ARO_CUR%U%NSIZE_WATER

PGZ0  (YSURFEX_ARO_CUR%U%NR_WATER(II)) = .001_JPRB
PGZ0H (YSURFEX_ARO_CUR%U%NR_WATER(II)) = .001_JPRB

ENDDO

PGZ0  = XG * PGZ0
PGZ0H = XG * PGZ0H

IF (LELAM) THEN
!  In E zone

  ZDGUN = REAL(KDGUNG)
  ZDGUX = REAL(KDGUXG)
  ZDLUN = REAL(KDLUNG)
  ZDLUX = REAL(KDLUXG)

  DO JI=KST,KEND
    ZEMASK(JI)=MAX(0.0,SIGN(1.0,(PINDX(JI)-ZDLUN)*(ZDLUX-PINDX(JI))))&
     & *MAX(0.0,SIGN(1.0,(PINDY(JI)-ZDGUN)*(ZDGUX-PINDY(JI))))
  ENDDO

  WHERE (ZEMASK(:) == 0.)
    PGZ0 (:) = 1.0
    PGZ0H(:) = 0.1
  END WHERE
ENDIF

IF (LHOOK) CALL DR_HOOK('ARO_GROUND_DIAG_Z0',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_GROUND_DIAG_Z0

