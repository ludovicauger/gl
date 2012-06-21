SUBROUTINE ESPNSDE(KM,KFIELD,PF,KSTARTPF,KDIMPF,PNSD,KSTARTNS,KDIMNS)


#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M
USE YEMGEO   , ONLY : EYWN

#ifdef DOC

!**** *ESPNSDE* - Compute North-South derivative in spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the North-south derivative

!**   Interface.
!     ----------
!        CALL ESPNSDE(KM,KFIELD,PF,PNSD)

!        Explicit arguments :  KM -zonal wavenumber
!        --------------------  KFIELD - number of fields
!                              PF  (NDGLSUR,2*KFIELD) - input field
!                              PNSD(NDGLSUR,2*KFIELD) - N-S derivative

!        Implicit arguments :  YOMLAP
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Patrick Le Moigne, CNRM/GMAP: from SPNSDE of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KM
INTEGER_M :: KSTARTPF, KDIMPF, KSTARTNS, KDIMNS

REAL_B :: PF(KDIMPF,NDGLSUR),PNSD(KDIMNS,NDGLSUR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JF, JN

!     LOCAL REAL SCALARS
REAL_B :: ZIN



!     ------------------------------------------------------------------

!*       1.    COMPUTE NORTH SOUTH DERIVATIVE.
!              -------------------------------


DO JN=1,NCPL2M(KM),2
  IN=(JN-1)/2
  ZIN=REAL(IN,JPRB)*EYWN
  DO JF=1,2*KFIELD
    PNSD(KSTARTNS+JF-1,JN) = -ZIN*PF(KSTARTPF+JF-1,JN+1)
    PNSD(KSTARTNS+JF-1,JN+1) =  ZIN*PF(KSTARTPF+JF-1,JN)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPNSDE
