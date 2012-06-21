      SUBROUTINE SUB5TO3

!**** *SUB5TO3* - ROUTINE TO SUBSTRACT SP5 TO SPA3 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SUB5TO3*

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
!        F. Rabier  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-10-10


      USE YOMDIM   , ONLY : NFD2D
      USE YOMSP    , ONLY : SPA2     ,SP5A2    ,SPVOR    ,SPDIV    ,
     &            SP5VOR   ,SP5DIV   ,SPT      ,SPQ      ,SP5T     ,SP5Q
      USE YOMJG    , ONLY : LNOQ

      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------

!*    1.    SUB SP5Ax to SPAx.
!           ------------------

      SPVOR(:,:) = SPVOR(:,:) - SP5VOR(:,:)
      SPDIV(:,:) = SPDIV(:,:) - SP5DIV(:,:)
      SPT(:,:)   = SPT(:,:)   - SP5T(:,:)

      IF (.NOT.LNOQ) THEN
        SPQ(:,:) = SPQ(:,:) - SP5Q(:,:)
      ENDIF

      SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP5A2(:,1:NFD2D)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUB5TO3
