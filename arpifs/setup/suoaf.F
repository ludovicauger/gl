      SUBROUTINE SUOAF


      USE YOMLUN   , ONLY : NULOUT
      USE YOMANCS  , ONLY : NMDI
      USE YOMOBS   , ONLY : LINCREM
      USE YOMCT0   , ONLY : LCANARI

#ifdef DOC

!**** *SUOAF*  - SETUP OBSERVATION ARRAY FORMAT

!     PURPOSE.
!     --------

!           SETUP OBSERVATION ARRAY FORMAT BY INITIALIZING COMMONS
!     RELATED TO CMA.

!**   INTERFACE.
!     ----------
!        *CALL* *SUOAF*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE

!     METHOD.
!     -------

!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!      SUCMA  - SETUP CMA FILE FORMAT

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        HEIKKI JARVINEN  *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL: 95-09-15

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!*    ------------------------------------------------------------------

!*          1.    SETUP CMA FILE FORMAT IN INCREMENTAL MODE

      CALL SUCMOCTP(NULOUT)
!      LINCREM = .TRUE.
      CALL SUCMA(LINCREM,LCANARI,NMDI)

!*    ------------------------------------------------------------------

!*          2.    SETUP REPORT AND DATUM EVENTS

      CALL SUEVENTS(NULOUT)

!*    ------------------------------------------------------------------

!*          3.    SETUP VARIOUS CODES

      CALL SUCODES

!*    ------------------------------------------------------------------

!*          4.    SETUP FLAG RELATED TEXTS

      CALL SUFLTXT(NULOUT)

!*    ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUOAF
