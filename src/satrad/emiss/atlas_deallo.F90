SUBROUTINE ATLAS_DEALLO()
! Purpose :
! -------
!   *ATLAS_DEALLO* : Deallocate the emissivity atlases

! Interface :
! ---------
!   *CALL* ATLAS_DEALLO()

! Input :
! -----
!   None.

! Output :
! ------
!   None.

! Externals :
! ---------
!   None.

! Method :
! ------

! Reference :
! ---------

! Author :
! ------
!   26-Sep-2014 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

!INTF_OFF
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMEMIS  , ONLY : GRID_EMIS_AN1, GRID_EMIS_AN2, GRID_DATA_MODEL, &
                    & GRID_ATLAS_SSMI, GRID_ATLAS_SSMIS, GRID_ATLAS_SEVIRI
! ----------------------------------------------------------------------------


!INTF_ON
IMPLICIT NONE
!INTF_END

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)     :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_DEALLO',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

!* 1.  For AMSU and ATMS

IF (ASSOCIATED(GRID_EMIS_AN1%index))     DEALLOCATE(GRID_EMIS_AN1%index)
IF (ASSOCIATED(GRID_EMIS_AN1%atlas))     DEALLOCATE(GRID_EMIS_AN1%atlas)
IF (ASSOCIATED(GRID_EMIS_AN2%index))     DEALLOCATE(GRID_EMIS_AN2%index)
IF (ASSOCIATED(GRID_EMIS_AN2%atlas))     DEALLOCATE(GRID_EMIS_AN2%atlas)
IF (ASSOCIATED(GRID_DATA_MODEL%index))   DEALLOCATE(GRID_DATA_MODEL%index)
IF (ASSOCIATED(GRID_DATA_MODEL%atlas))   DEALLOCATE(GRID_DATA_MODEL%atlas)

! ----------------------------------------------------------------------------

!* 2.  For SSMI

IF (ASSOCIATED(GRID_ATLAS_SSMI%index))   DEALLOCATE(GRID_ATLAS_SSMI%index)
IF (ASSOCIATED(GRID_ATLAS_SSMI%atlas))   DEALLOCATE(GRID_ATLAS_SSMI%atlas)

! ----------------------------------------------------------------------------

!* 3.  For SSMIS

IF (ASSOCIATED(GRID_ATLAS_SSMIS%index))  DEALLOCATE(GRID_ATLAS_SSMIS%index)
IF (ASSOCIATED(GRID_ATLAS_SSMIS%atlas))  DEALLOCATE(GRID_ATLAS_SSMIS%atlas)

! ----------------------------------------------------------------------------

!* 4.  For SEVIRI

IF (ASSOCIATED(GRID_ATLAS_SEVIRI%atlas))   DEALLOCATE(GRID_ATLAS_SEVIRI%atlas)
IF (ASSOCIATED(GRID_ATLAS_SEVIRI%index))   DEALLOCATE(GRID_ATLAS_SEVIRI%index)

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_DEALLO',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_DEALLO
