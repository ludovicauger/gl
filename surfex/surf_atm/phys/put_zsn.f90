!     ########################################
      SUBROUTINE PUT_ZS_n(HPROGRAM,KI,PZS)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################
!
!!****  *PUT_ZS_n* - routine to modify surface oropgraphy of each tile using atmospheric
!                    model orography
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     01/2004
!!      P. Le Moigne 05/2007: write model orography over each tile
!-------------------------------------------------------------------------------
!      
USE MODD_SURF_ATM_n, ONLY : NSIZE_WATER, NSIZE_TOWN, NSIZE_NATURE, &
                            NR_WATER,    NR_TOWN,    NR_NATURE, &
                            CWATER, NSIZE_SEA, NR_SEA  
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM
INTEGER,             INTENT(IN)  :: KI      ! horizontal dim. of cover
REAL, DIMENSION(KI), INTENT(IN)  :: PZS     ! orography
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL, DIMENSION(:), ALLOCATABLE :: ZP_ZS    ! atmospheric model orography           (m)
!
!-------------------------------------------------------------------------------
!
!*       1. Full surface
!           ------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PUT_ZS_N',0,ZHOOK_HANDLE)
CALL PUT_ZS_SURF_ATM_n(HPROGRAM,KI,PZS)
!
!-------------------------------------------------------------------------------
!
!*       2. inland water
!           ------------
!
IF (NSIZE_WATER > 0) THEN
!
   CALL PACK_ZS(NSIZE_WATER,NR_WATER)
!
   CALL PUT_ZS_INLAND_WATER_n(HPROGRAM,NSIZE_WATER,ZP_ZS,CWATER)
!
   DEALLOCATE(ZP_ZS)
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!*       3. nature
!           ------
!
IF (NSIZE_NATURE > 0) THEN
!
   CALL PACK_ZS(NSIZE_NATURE,NR_NATURE)
!
   CALL PUT_ZS_NATURE_n(HPROGRAM,NSIZE_NATURE,ZP_ZS)
!
   DEALLOCATE(ZP_ZS)
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!*       4. town
!           ----
!
IF (NSIZE_TOWN > 0) THEN
!
   CALL PACK_ZS(NSIZE_TOWN,NR_TOWN)
!
   CALL PUT_ZS_TOWN_n(HPROGRAM,NSIZE_TOWN,ZP_ZS)
!
   DEALLOCATE(ZP_ZS)
!
ENDIF
!
!----------------------------------------------------------------------------------
!
!        5.sea

IF (NSIZE_SEA > 0) THEN

   CALL PACK_ZS(NSIZE_SEA,NR_SEA)

   CALL PUT_ZS_SEA_n(HPROGRAM,NSIZE_SEA,ZP_ZS)

   DEALLOCATE(ZP_ZS)

ENDIF
!
!
!
!
IF (LHOOK) CALL DR_HOOK('PUT_ZS_N',1,ZHOOK_HANDLE)
CONTAINS
!=======================================================================================
SUBROUTINE PACK_ZS(KSIZE,KMASK)
!
INTEGER, INTENT(IN)               :: KSIZE
!
INTEGER, INTENT(IN), DIMENSION(:) :: KMASK
!
INTEGER JJ
!
! input arguments:
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PUT_ZS_N:PACK_ZS',0,ZHOOK_HANDLE)
ALLOCATE(ZP_ZS       (KSIZE))
!
DO JJ=1,KSIZE
  ZP_ZS(JJ)         = PZS         (KMASK(JJ))
ENDDO
!
IF (LHOOK) CALL DR_HOOK('PUT_ZS_N:PACK_ZS',1,ZHOOK_HANDLE)
END SUBROUTINE PACK_ZS
!=======================================================================================
!
END SUBROUTINE PUT_ZS_n
