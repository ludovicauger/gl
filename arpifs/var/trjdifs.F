      SUBROUTINE TRJDIFS

!**** *TRJDIFS* - Routine to CALCULATE DIFFERENCE FIELDS IN
!****             SPECTRAL SPACE

!     Purpose.
!     --------
!*          DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SP3) AND
!*          THE FIRST GUESS (CURRENTLY IN SP7), STORING THE RESULTS IN SP3

!**   Interface.
!     ----------
!        *CALL* *TRJDIFS*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        W. HECKLEY  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-01-08
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-06-06 L. Isaksen - Adapted for Message Passing
!        Modified : 98-07-06 E.Andersson- TOVS control variable

      USE YOMDIM   , ONLY : NFD2D
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2
      USE YOMVAR   , ONLY : LTOVSCV
      USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVBG
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT NONE
!     ------------------------------------------------------------------

!*    1.    DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SP3) AND
!*          THE FIRST GUESS (CURRENTLY IN SP7), STORING THE RESULTS IN SP3.
!           ----------------------------------------------------------

!     3-D FIELDS
      SPA3(:,:,:) = SPA3(:,:,:) - SP7A3(:,:,:)

!     2-D FIELDS
      SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP7A2(:,1:NFD2D)

!     TOVS CONTROL VARIABLE
      IF(LTOVSCV) THEN
        WHERE(TOVSCVBG(:,:).NE.RMDI)
     &    TOVSCVX(:,:)=TOVSCVX(:,:)-TOVSCVBG(:,:)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE TRJDIFS
