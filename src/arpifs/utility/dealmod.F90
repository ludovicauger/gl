SUBROUTINE DEALMOD

!**** *DEALMOD* - Deallocate unnecessary model fields for screening

!     Purpose.
!     -------
!           Deallocate unnecessary model fields for screening

!**   Interface.
!**   ---------
!**         DEALMOD is called from routine SCREEN

!     Author.
!     -------
!        H. JARVINEN *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-12-10
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        JJMorcrette 20070321 Prognostic aerosols for rad and clouds
!------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMVX    , ONLY : VMAX,VMAXBELOW
USE YOMRINC  , ONLY : SPA3I    ,SPA2I
USE YOMSP    , ONLY : SPA3     ,SPA2
USE GRIDPOINT_BUFFERS_MIX , ONLY : ALLOCATED_GRIDPOINT_BUFFER ,&
 & DEALLOCATE_GRIDPOINT_BUFFER  
USE YOMSLPHY , ONLY : SAVTEND
USE YOMRADF  , ONLY : EMTD     ,TRSW     ,EMTC     ,TRSC     ,&
 & TAUAER   ,SRSWD    ,SRLWD    ,SRSWDCS  ,SRLWDCS ,SRSWDV   ,&
 & SRSWDUV  ,EDRO     ,SRSWPAR  ,SRSWUVB  ,SRSWPARC,SRSWTINC
IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

!*           1.2   DECLARED IN YOMAUXB

IF (LHOOK) CALL DR_HOOK('DEALMOD',0,ZHOOK_HANDLE)
IF(ALLOCATED_GRIDPOINT_BUFFER (GAUXBUF)  ) &
 & CALL DEALLOCATE_GRIDPOINT_BUFFER (GAUXBUF)  

!*           1.5   DECLARED IN YOMVX

IF(ALLOCATED (VMAX)     )  DEALLOCATE (VMAX)
IF(ALLOCATED (VMAXBELOW))  DEALLOCATE (VMAXBELOW)

!*           1.6   DECLARED IN YOMRINC

IF(ALLOCATED (SPA3I)    )  DEALLOCATE (SPA3I)
IF(ALLOCATED (SPA2I)    )  DEALLOCATE (SPA2I)

!*           1.7   DECLARED IN YOMSP

IF(ALLOCATED (SPA2)     )  DEALLOCATE (SPA2)
IF(ALLOCATED (SPA3)     )  DEALLOCATE (SPA3)

IF(ALLOCATED (SAVTEND)  )  DEALLOCATE (SAVTEND)

IF (ALLOCATED(EMTD      )) DEALLOCATE        (EMTD      )
IF (ALLOCATED(TRSW      )) DEALLOCATE        (TRSW      )
IF (ALLOCATED(EMTC      )) DEALLOCATE        (EMTC      )
IF (ALLOCATED(TRSC      )) DEALLOCATE        (TRSC      )
IF (ALLOCATED(TAUAER    )) DEALLOCATE        (TAUAER    )
IF (ALLOCATED(SRSWD     )) DEALLOCATE        (SRSWD     )
IF (ALLOCATED(SRLWD     )) DEALLOCATE        (SRLWD     )
IF (ALLOCATED(SRSWDCS   )) DEALLOCATE        (SRSWDCS   )
IF (ALLOCATED(SRLWDCS   )) DEALLOCATE        (SRLWDCS   )
IF (ALLOCATED(SRSWDV    )) DEALLOCATE        (SRSWDV    )
IF (ALLOCATED(SRSWDUV   )) DEALLOCATE        (SRSWDUV   )
IF (ALLOCATED(EDRO      )) DEALLOCATE        (EDRO      )
IF (ALLOCATED(SRSWPAR   )) DEALLOCATE        (SRSWPAR   )
IF (ALLOCATED(SRSWUVB   )) DEALLOCATE        (SRSWUVB   )
IF (ALLOCATED(SRSWPARC  )) DEALLOCATE        (SRSWPARC  )
IF (ALLOCATED(SRSWTINC  )) DEALLOCATE        (SRSWTINC  )
!------------------------------------------------------

!*        2.    RETURN
!               ------

IF (LHOOK) CALL DR_HOOK('DEALMOD',1,ZHOOK_HANDLE)
END SUBROUTINE DEALMOD
