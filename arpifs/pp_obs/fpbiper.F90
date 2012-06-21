SUBROUTINE FPBIPER(KDLUX,KDGUX,KDLON,KDGL,KNUBI,KD1,PGPBI)

#ifdef DOC

!****   *FPBIPER*  - Full-POS interface for double periodicisation 

!   purpose  :
!   --------
!     To bi-periodicise the post-processed fields, or just fill the extension zone 
!      with the mean value of C+I area

!**   INTERFACE.
!     ----------
!         *CALL*   *FPBIPER*(KDLUX,KDGUX,KDLON,KDGL,KNUBI,KD1,PGPBI) 

!        EXPLICIT ARGUMENTS
!        --------------------
!         KDLUX : upper bound for the x (or longitude) dimension of  C U I.
!         KDGUX : upper bound for the y (or latitude) dimension of  C U I.
!         KDLON : upper bound for the x (or longitude) dimension of the gridpoint array on C U I U E
!         KDGL  : upper bound for the y (or latitude) dimension of the gridpoint array on C U I U E
!         KNUBI : number of horizontal fields to doubly-periodicise.
!         KD1   : dimension of input/output array
!         PGPBI : input/output gridpoint array on C U I U E.

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      ESPLIN  spline extension
!      ESMOOTH smoothing across to get isotropy.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-07-18
!        Modified : 95-12-28 R. El Khatib (Possibility to just fill E area 
!                                          with the mean value of C+I area
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M, INTENT(IN) ::    KDLUX, KDGUX, KDLON, KDGL
INTEGER_M, INTENT(IN) ::    KNUBI, KD1
REAL_B,    INTENT(INOUT) :: PGPBI(KD1,KNUBI)

REAL_B :: ZGPBI(KDLON,KNUBI,KDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISTAE, ISTAR, JGL, JI, JLON, JNUBI

!     LOCAL REAL SCALARS
REAL_B :: ZALFA, ZMEAN, ZSUM



!*         1. PREPARE INPUT ARRAY
!             ------------------

DO JNUBI=1,KNUBI
  ISTAE=0
  DO JGL=1,KDGUX
    DO JLON=1,KDLUX
      ZGPBI(JLON,JNUBI,JGL)=PGPBI(ISTAE+JLON,JNUBI)
    ENDDO
    ISTAE=ISTAE+KDLUX
  ENDDO
ENDDO


!*         2. DOUBLY-PERIODICISE OR FILL EXTENSION ZONE
!             -----------------------------------------

ZALFA = _ZERO_
CALL ESPLIN(1,KDLON,1,KDGL,KDLUX,KDGUX,1,KDLON,1,KDGL,KNUBI,ZGPBI,ZALFA,&
 &.TRUE.,.TRUE.)
CALL ESMOOTH(1,KDLON,1,KDGL,KDLUX,KDGUX,1,KDLON,1,KDGL,KNUBI,ZGPBI,.TRUE.,&
 &.TRUE.)

!*         3. RE-ARRANGE OUTPUT ARRAY
!             -----------------------

ISTAR=0
ISTAR=ISTAR+KDLON
ISTAE=0

DO JNUBI=1,KNUBI
  ISTAE=0
  DO JGL=1,KDGL
    DO JLON=1,KDLON
      PGPBI(ISTAE+JLON,JNUBI)=ZGPBI(JLON,JNUBI,JGL)
    ENDDO
    ISTAE=ISTAE+KDLON
  ENDDO
ENDDO

RETURN
END SUBROUTINE FPBIPER
