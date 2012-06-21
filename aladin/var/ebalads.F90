SUBROUTINE EBALADS(LDADD,PNOR,KFIELD,KFLSUR,KUMP,KMSMAX,KESM0,KSPEC2,PVOR,PZ)


#include "tsmbkind.h"

USE YOMCST   , ONLY : ROMEGA
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M  ,NPME   ,RLEPINM
USE YEMGEO   , ONLY : ERPK


!**** *BALADS*  - Selfadjoint linear balance equation (constant f)
!                              for ALADIN

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height conversion

!**   Interface.
!     ----------
!        *CALL* *EBALADS(LDADD,PNOR,KFIELD,KFLSUR,KUMP,KSMAX,KASM0,
!                           KSPEC2,PVOR:input,PZ:output)

!     Explicit arguments :
!     --------------------
!      Input:
!        LDADD switch : true if operator is additive,
!                       false if PZ is overwritten
!        PNOR normalization factor of PZ (1 for Phi, 1/RG for height)
!        KFIELD number of fields to process
!        KFLSUR array dimension
!        KUMP number of spectral zonal waves handled by this PE
!        KSMAX truncation n of spectral arrays
!        KASM0(0:KSMAX) index of spectral array coeff (n,m) for each m
!        KSPEC2 dimension of spectral arrays=(ksmax+1)*(ksmax+2)
!        PVOR(KFLSUR,KSPEC2) input vorticity fields
!        PZ(KFLSUR,KSPEC2) equivalent height perturbations in geostrophic
!                      framework including beta effect

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       Solve linear balance equation in spectral space
!       to convert vorticity into geopotential.
!       WARNING: the mean height PZ(KESM0(0)) is set to zero regardless
!          of LDADD. One should set it to 5560m for z500 field.
!          (In the adjoint, the mean vorticity gradient is always zero.)
!       Method.
!       solve phi=f*lepin.vor

!    Remark:   Is it OK in ALADIN to overwrite mean wind??????
!    -------



!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        Rochas,la Meteorologie, V-17-1971,p.32 (in French).
!          (spherical geometry)
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Grgeor Gregoric *CNRM/GMAP/EXT*    (based on BALADS)

!     Modifications.
!     --------------
!        Original : 97-06-27
!        Modified : 97-11-13 A. Horanyi  phasing with ARPEGE
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!     ------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLSUR
INTEGER_M :: KMSMAX
INTEGER_M :: KSPEC2
INTEGER_M :: KUMP


LOGICAL LDADD
REAL_B :: PNOR
REAL_B :: PVOR(KFLSUR,KSPEC2),PZ(KFLSUR,KSPEC2)
INTEGER_M :: KESM0(0:KMSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, INM, JF, JMLOC, JN, JNM

!     LOCAL REAL SCALARS
REAL_B :: RCCOR

!     -----------------------------------------------------------------

!*    1. SOLVE LINEAR BALANCE EQUATION.
!        ------------------------------

DO JF=1,KFIELD
  IF (.NOT.LDADD) THEN
    DO JNM=1,KSPEC2
      PZ(JF,JNM)=_ZERO_
    ENDDO
  ENDIF

!      The mean is always zero


  PZ(JF,KESM0(0))=_ZERO_

!      Balance vorticity (s-1) ---> geopotential height (m)


  RCCOR=_TWO_*ROMEGA*ERPK

  DO JMLOC=1,KUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      INM=KESM0(IM)+JN
      PZ(JF,INM)=PZ(JF,INM)+RCCOR*RLEPINM(NPME(IM)+JN/4)*PVOR(JF,INM)*PNOR
    ENDDO
  ENDDO

ENDDO
RETURN
END SUBROUTINE EBALADS
