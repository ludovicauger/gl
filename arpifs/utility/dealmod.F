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

!------------------------------------------------------


      USE YOMGT0B  , ONLY : GT0BUF
      USE YOMAUXB  , ONLY : GAUXBUF
      USE YOMGT9B  , ONLY : GT9BUF
      USE YOMGPPB  , ONLY : GPPBUF
      USE YOMVX    , ONLY : VMAX
      USE YOMGPUAB , ONLY : GPUABUF
      USE YOMRINC  , ONLY : SPA3I    ,SPA2I
      USE YOMSP    , ONLY : SPA3     ,SPA2


!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

!*           1.1    DECLARED IN YOMGT0B

      IF(ALLOCATED (GT0BUF)   )  DEALLOCATE (GT0BUF)

!*           1.2   DECLARED IN YOMAUXB

      IF(ALLOCATED (GAUXBUF)  )  DEALLOCATE (GAUXBUF)

!*           1.3   DECLARED IN YOMGT9B

      IF(ALLOCATED (GT9BUF)   )  DEALLOCATE (GT9BUF)

!*           1.4   DECLARED IN YOMGPPB

      IF(ALLOCATED (GPPBUF)   )  DEALLOCATE (GPPBUF)

!*           1.5   DECLARED IN YOMVX

      IF(ALLOCATED (VMAX)     )  DEALLOCATE (VMAX)

!*           1.6   DECLARED IN YOMGPUAB

      IF(ALLOCATED (GPUABUF)  )  DEALLOCATE (GPUABUF)

!*           1.7   DECLARED IN YOMRINC

      IF(ALLOCATED (SPA3I)    )  DEALLOCATE (SPA3I)
      IF(ALLOCATED (SPA2I)    )  DEALLOCATE (SPA2I)

!*           1.8   DECLARED IN YOMSP

      IF(ALLOCATED (SPA2)     )  DEALLOCATE (SPA2)
      IF(ALLOCATED (SPA3)     )  DEALLOCATE (SPA3)

!------------------------------------------------------

!*        2.    RETURN
!               ------

      RETURN
      END SUBROUTINE DEALMOD
