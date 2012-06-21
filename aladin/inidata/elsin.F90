SUBROUTINE ELSIN(LDNMI,LDDFI)

!**** *ELSIN* - LAM Initialization
!     Purpose :  Initialize by NMI or Digital filters
!     -------


!** Interface :
!   ----------
!              *CALL* *ELSIN( )
!              Explicit arguments :
!              -------------------
!                 LDNMI : logical equal TRUE if NMI
!                 LDDFI : logical equal TRUE if Digital filters
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            ELSWFC : write two idem compacted lateral boundary files
!                     to be used in the initialization
!            EDFI  : Digital filters routine
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq    *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-07-16
!        V. Ivanovici : 92-11-13
!        Modified : 95-06-04  F90-LD
!        Modified : 97-07-10  Patrick Le Moigne: change call to edfi
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDDFI
LOGICAL LDNMI



!----------------------------------------------------------------------

!*    1. Normal Mode Initialization call
!    -----------------------------------



IF (LDNMI) THEN
  WRITE(UNIT=NULOUT,FMT='(A)') 'NMI NOT YET IMPLENTED'
ENDIF
!----------------------------------------------------------------------

!*    2. Digital filters initialization call
!    -----------------------------------------------------



IF (LDDFI) THEN
  CALL EDFI
ENDIF
RETURN
END SUBROUTINE ELSIN
