      SUBROUTINE SP7TO3

!**** *SP7TO3* - Routine to copy SP7 spectral array to SP3 arrays

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SP7TO3*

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
!        J.-N. Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-01-26
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-15 M.Hamrud  Prep. for dist.mem.
!        Modified : 97-05    G. Gregoric and S. Issara 3DVAR ALADIN


      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2
      USE YOMCT0   , ONLY : LELAM
      USE YEMSP    , ONLY : SPA1     ,SP7A1

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*    1.    COPY SPECTRAL ARRAYS
!           --------------------

!     3-D FIELDS
      SPA3(:,:,:) = SP7A3(:,:,:)

!     2-D FIELDS
      SPA2(:,:) = SP7A2(:,:)

!     1-D FIELDS
      IF (LELAM) THEN
        SPA1(:,:) = SP7A1(:,:)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SP7TO3


