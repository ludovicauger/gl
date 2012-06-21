      SUBROUTINE ADDFGS

!**** *ADDFGS* - Routine to ADD FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ADDFGS*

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
!        Original : 91-02-20
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 95-12-12 by M.Hamrud  : Array syntax for vect. 
!        Modified 98-07-06 E.Andersson  : TOVS control variable

      USE YOMDIM   , ONLY : NFD2D
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2
      USE YOMVAR   , ONLY : LTOVSCV
      USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVBG
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    1.    ADD THE FIRST GUESS TO THE SP3 ARRAYS
!           --------------------------------------

!     3-D FIELDS
      SPA3(:,:,:) = SPA3(:,:,:) + SP7A3(:,:,:)

!     2-D FIELDS
      SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) + SP7A2(:,1:NFD2D)

!     TOVS CONTROL VARIABLE
      IF(LTOVSCV) THEN
        WHERE(TOVSCVBG(:,:).NE.RMDI)
     &      TOVSCVX(:,:)=TOVSCVX(:,:)+TOVSCVBG(:,:)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ADDFGS
