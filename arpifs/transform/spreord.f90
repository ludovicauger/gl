      SUBROUTINE SPREORD(KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)


      USE YOMDIM   , ONLY : NSEFRE   ,NSPEC2G
      USE YOMCT0   , ONLY : LELAM

#ifdef DOC

!**** *SPREORD*  - Reorder spectral data from old to new (grib-like) ordering
!                  or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering 
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.
:           DM : model ordering is the ordering suitable for distribution.

!**   Interface.
!     ----------
!        *CALL* *SPREORD

!        Explicit arguments :
!        --------------------
!        PSPFILE          : Spectral array ready to be used for file
!        PSPBUF           : Spectral (buffer) array ready to be used in model
!        KFLEV            : Number of fields
!        LD_FILE_TO_MODEL : .TRUE. to order from file to model data structure

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-06-10
!        R. El Khatib : 98-02-13 : direct and reverse order ; DM aspect.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      LOGICAL, INTENT(IN) :: LD_FILE_TO_MODEL
      INTEGER, INTENT(IN) :: KFLEV
      REAL, INTENT(INOUT) :: PSPFILE(KFLEV,NSEFRE),PSPBUF(KFLEV,NSPEC2G)

!     ------------------------------------------------------------------

      IF (LELAM) THEN
        CALL ESPAREORD(KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)
      ELSE
        CALL SPAREORD(KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPREORD
