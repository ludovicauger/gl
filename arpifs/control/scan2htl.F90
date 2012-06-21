SUBROUTINE SCAN2HTL(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMDYN   , ONLY : LFREIN
USE YOMVX    , ONLY : VMAX

#ifdef DOC

!**** *SCAN2HTL* - Caller for SCAN2MTL

!     Purpose.
!     --------
!        Prepare for calling SCAN2MTL by setting
!        up IO-scheme etc. Call SCAN2MTL - multi-tasking interface
!        to Fourier and grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2HTL(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MTL  - comp. in fourier/grid-point space
!     ---------- 

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        Modified : 93-01-18 M.Hamrud (use only one Fourier file)
!        Modified : 94-07-28 J.N. Thepaut (alloc obs arrays for incremental)
!        Modified : 95-10-30 M.Hamrud (Changed CDCONF form)
!        Modified : 95-12-05 F. Bouttier (alloc trajectory obs arrays)
!        Modified : 96-02-20 L.Isaksen (Message Passing option added)
!        Modified : 97-10-02 D. Dent   (replace SECOND by USER_CLOCK)
!        Modified : 98-06-16 C. Temperton (TL of semi-Lagrangian)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified : 99-03-15 C. Temperton (TL of s-L, LMESSP=.T.)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



CHARACTER*9 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCKS, IGLN, IGLX, IMAXRECS,  IREADS,&
             &IWORK, J, JGL, JLEV, JROC

!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT/FOURIER SPACE.
!              ---------------------------------------------------


!     Provisional protection in order to avoid using an unitialized
!     value of VMAX in SPC if LFREIN=.T.
!     To be updated when coding linear tangent code of enhanced diffusion.

IF (LFREIN.AND.(CDCONF(4:4) /= '0')) THEN
  DO JLEV=1,NFLEVG
    VMAX(JLEV)=_ZERO_
  ENDDO
ENDIF

!     -------------------------------------------------------------

CALL SCAN2MTL(CDCONF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SCAN2HTL




