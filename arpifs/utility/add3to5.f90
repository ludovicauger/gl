      SUBROUTINE ADD3TO5

!**** *ADD5TO3* - ROUTINE TO ADD SP5 AND SP3 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *ADD3TO5*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        J.N. Thepaut based on ADD5TO3  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-07-29
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 95-12-12 by M.Hamrud  : Array syntax for vect. 
!        Modified 97-12-01 by E.Holm    : Ozone included
!        Modified 97-05-23 by L. Dragulanescu: Mean wind for ALADIN


      USE YOMDIM   , ONLY : NFD2D    ,LSPO3
      USE YOMSP    , ONLY : SPA2     ,SP5A2    ,SPVOR    ,SPDIV    ,
     &            SP5VOR   ,SP5DIV   ,SPT      ,SPQ      ,SPO3     ,
     &            SP5T     ,SP5Q     ,SP5O3
      USE YEMSP    , ONLY : SPA1     ,SP5A1
      USE YOMCT0   , ONLY : LELAM

      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------

!*    1.    ADD SP5Ax to SPAx.
!           ------------------

      SP5VOR(:,:) = SPVOR(:,:) + SP5VOR(:,:)
      SP5DIV(:,:) = SPDIV(:,:) + SP5DIV(:,:)
      SP5T(:,:)   = SPT(:,:)   + SP5T(:,:)
      SP5Q(:,:)   = SPQ(:,:)   + SP5Q(:,:)

      IF (LSPO3) THEN
        SP5O3(:,:)  = SPO3(:,:)  + SP5O3(:,:)
      ENDIF 

      SP5A2(:,1:NFD2D) = SPA2(:,1:NFD2D) + SP5A2(:,1:NFD2D)

      IF (LELAM) SP5A1(:,:) = SPA1(:,:) + SP5A1(:,:)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ADD3TO5
