SUBROUTINE ESPNSDE0AD(KM,KFIELD,PF,PNSD)


#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2MG
USE YEMGEO   , ONLY : EYWN

#ifdef DOC

!**** *ESPNSDE0* - Compute North-South derivative in spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the North-south derivative

!**   Interface.
!     ----------
!        CALL ESPNSDE0(KM,KFIELD,PF,PNSD)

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


REAL_B :: PF(NDGLSUR,2*KFIELD),PNSD(NDGLSUR,2*KFIELD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JF, JN

!     LOCAL REAL SCALARS
REAL_B :: ZIN



!     ------------------------------------------------------------------

!*       1.    COMPUTE NORTH SOUTH DERIVATIVE.
!              -------------------------------


DO JN=1,NCPL2MG(KM),2
  IN=(JN-1)/2
  ZIN=REAL(IN,JPRB)*EYWN
  DO JF=1,2*KFIELD
    PF(JN+1,JF) =PF(JN+1,JF)-ZIN* PNSD(JN  ,JF)
    PF(JN  ,JF) =PF(JN  ,JF)+ZIN* PNSD(JN+1,JF)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPNSDE0AD
