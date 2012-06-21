      SUBROUTINE SUGRIDU(KFILE)


      USE YOMCT0   , ONLY : LARPEGEF

#ifdef DOC

!**** *SUGRIDU*  - Routine to initialize the upper air grid point
!                  fields of the model.

!     Purpose.
!     --------
!           Initialize the upper air grid point fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDU*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which  file is to be read

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  SUGRIDUG - initialize from GRIB file
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-06-30
!        Modified 95-03-07 by E. Bazile : CALL SUGRIDUA (liquid water)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!      -----------------------------------------------------------


!*       1.    INITIALIZE UPPER AIR GRIDPOINT FIELD.
!              -------------------------------------

!*       1.1   INITIALIZE FIELDS FROM *FA* FILE.
      IF(LARPEGEF) THEN
        CALL SUGRIDUA
      ENDIF

!*       1.2   INITIALIZE FIELDS FROM GRIB FILES.
      IF(.NOT.LARPEGEF) THEN
        CALL SUGRIDUG(KFILE)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDU
