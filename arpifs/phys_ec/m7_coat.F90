SUBROUTINE M7_COAT (PM6RP_LON_LEV, PCRTCST)
        
  ! Purpose:
  ! ---------
  ! *m7_coat* calculates the number of sulfate 
  !           molecules required to coat a particle
  !           with cLayerThickness of sulfate
  !
  ! Author:
  ! ---------
  ! Philip Stier, MPI                          2001
  !
  ! Interface:
  ! ---------
  ! *m7_coat* is called from *m7_concoag*
  !
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7,ONLY : NMOD     ,CLAYERTHICKNESS      ,CMR2RAS
USE YOMCST    ,ONLY : RPI

IMPLICIT NONE

!- Inputs
!  ------
REAL(KIND=JPRB),INTENT(IN) :: PM6RP_LON_LEV(NMOD)    ! Ambient radii for current
!                                                    ! longitude and level [cm]
!- Outputs
!  -------
REAL(KIND=JPRB),INTENT(OUT):: PCRTCST(NMOD)          ! Critical constant, i.e. number of
!                                                    ! sulfate to cover an average particle
!                                                    ! of the mode with a layer of the 
!                                                    ! thickness determined by cLayerThickness.

!- Local arrays
INTEGER(KIND=JPIM) :: JMOD 

REAL(KIND=JPRB)    :: ZRAS(NMOD)             ! Radius of average surface 
!                                            ! for a single particle [cm]
REAL(KIND=JPRB)    :: ZAS(NMOD)              ! Average surface 
!                                            ! for single particle [cm+2]
        
REAL(KIND=JPRB)    :: ZSURF_MOLEC  

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_COAT',0,ZHOOK_HANDLE)

ZSURF_MOLEC = 2.39E-15_JPRB ! Average cross-section 
!                           ! of a single H2SO4 molecule [cm+2]

!--- 1) Calculate the radii of average surface for modes 5-7:

ZRAS(5) = PM6RP_LON_LEV(5) * CMR2RAS(5)
ZRAS(6) = PM6RP_LON_LEV(6) * CMR2RAS(6)
ZRAS(7) = PM6RP_LON_LEV(7) * CMR2RAS(7)

DO JMOD=5, 7
           
!--- 2) Calculate the average surface of an particle for modes 5-7:

  ZAS(JMOD)    = 4._JPRB * ZRAS(JMOD)**2 * RPI

!--- 3) Determine the number of sulfate molecules needed to form
!       a cLayerThickness thick layer of sulfate on the particles
!       in modes 5-7:
           
  PCRTCST(JMOD) = (ZAS(JMOD) / ZSURF_MOLEC) * CLAYERTHICKNESS

ENDDO

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_COAT',1,ZHOOK_HANDLE)
END SUBROUTINE M7_COAT
