      SUBROUTINE SUAFN

      USE YOMCT0   , ONLY : NPRINTLEV
      USE YOMLUN   , ONLY : NULNAM
      USE YOMAFN

#ifdef DOC

!**** *SUAFN*  - INITIALIZE ARPEGE FIELD DESCRIPTORS

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMAFN.

!**   INTERFACE.
!     ----------
!       *CALL* *SUAFN*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS. 

!     EXTERNALS.
!     ----------
!        Calls SUAFN1 and SUAFN2.
!        Is called by SU0YOMA.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD and J. NICOLAU (97-09-03):
!         - cleaning for CY18, modularisation into SUAFN1 and SUAFN2,
!           recoding as consequences of the removal of 'EQUIVALENCE' 
!           instructions in YOMAFN.
!        Modified by D. Giard (97-12-16) : frozen deep soil water
!        R. El Khatib : 98-04-08 SUAFN --> SUAFN+SUAFN3
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

#include "namafn.h"

!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           -------------------

      CALL SUAFN1


!*       2. READ NAMELIST
!           -------------

      CALL POSNAM(NULNAM,'NAMAFN')
      READ(NULNAM,NAMAFN)


!*       3. SET EQUIVALENCES
!           ----------------

      CALL SUAFN2


!*       4. PRINT OUT FINAL VALUES
!           ----------------------

      IF (NPRINTLEV.GE.1) THEN
        CALL SUAFN3
      ENDIF

      RETURN
      END SUBROUTINE SUAFN
