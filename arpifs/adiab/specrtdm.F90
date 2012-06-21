SUBROUTINE SPECRTDM(KDIR)

!**** *SPECRT* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd) or
!                spectral coeffs of T from TV and Q

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd) or T

!**   Interface.
!     ----------
!        *CALL* *SPECRTDM(KDIR)

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :  
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton  *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-05-16
!        Modified : 95-12-22 M.Hamrud    Change of ZT etc. layout
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        F.Rabier : 95-12-12 Also computes T from TV and Q
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - one dummy argument less in CALL SPEREE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFGPUA   ,NFLSUR   ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LSPL     ,LSPI
USE YOMCST   , ONLY : RD
USE YOMGPUAB , ONLY : GPUABUF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIR



REAL_B :: ZT(NGPTOT,NFLEVG)
REAL_B :: ZQ(NGPTOT,NFLEVG)
REAL_B :: ZL(NGPTOT,NFLEVG)
REAL_B :: ZI(NGPTOT,NFLEVG)
REAL_B :: ZCP (NGPTOT,NFLEVG)
REAL_B :: ZR  (NGPTOT,NFLEVG)
REAL_B :: ZKAP(NGPTOT,NFLEVG)
REAL_B :: ZGPP(NPROMA,NFGPUA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFLP, IGPI, IGPL, IGPQ, IOFF, IPCT, IST, JKGLO, JL, JLEV


INTERFACE
#include "sc2rdg.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.    COMPUTES SPECTRAL COEFFS OF 'TV' OR T
!              -------------------------------------

IPCT=1
IFLP=0
IF(LGPQ)THEN
  IGPQ=IFLP
  IFLP=IFLP+NFLEVG
ENDIF
IF(LGPO3) IFLP=IFLP+NFLEVG
IF(LGPL)THEN
  IGPL=IFLP
  IFLP=IFLP+NFLEVG
ENDIF
IF(LGPI)THEN
  IGPI=IFLP
  IFLP=IFLP+NFLEVG
ENDIF

CALL SPEREE(NFLSUR,NFLEVG,SPT,ZT)
IF(LGPQ) THEN
!$OMP PARALLEL DO &
!$OMP&PRIVATE(JKGLO,IST,IEND,IOFF,ZGPP,JLEV,JL)
  DO JKGLO=1,NGPTOT,NPROMA
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IOFF=JKGLO
    CALL SC2RDG(GPUABUF,IPCT,JKGLO,IST,IEND,ZGPP)
    DO JLEV=1,NFLEVG
      DO JL=IST,IEND
        ZQ(JL+IOFF-1,JLEV)=ZGPP(JL,IGPQ+JLEV)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSE
  CALL SPEREE(NFLSUR,NFLEVG,SPQ,ZQ)
ENDIF
IF(LGPL) THEN
!$OMP PARALLEL DO &
!$OMP&PRIVATE(JKGLO,IST,IEND,IOFF,ZGPP,JLEV,JL)
  DO JKGLO=1,NGPTOT,NPROMA
    IST =1
    IOFF=JKGLO
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(GPUABUF,IPCT,JKGLO,IST,IEND,ZGPP)
    DO JLEV=1,NFLEVG
      DO JL=IST,IEND
        ZL(JL+IOFF-1,JLEV)=ZGPP(JL,IGPL+JLEV)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSEIF(LSPL) THEN
  CALL SPEREE(NFLSUR,NFLEVG,SPW,ZL)
ENDIF
IF(LGPI) THEN
!$OMP PARALLEL DO &
!$OMP&PRIVATE(JKGLO,IST,IEND,IOFF,ZGPP,JLEV,JL)
  DO JKGLO=1,NGPTOT,NPROMA
    IOFF=JKGLO
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(GPUABUF,IPCT,JKGLO,IST,IEND,ZGPP)
    DO JLEV=1,NFLEVG
      DO JL=IST,IEND
        ZI(JL+IOFF-1,JLEV)=ZGPP(JL,IGPI+JLEV)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSEIF(LSPI) THEN
  CALL SPEREE(NFLSUR,NFLEVG,SPS,ZI)
ENDIF


!$OMP PARALLEL DO PRIVATE(JKGLO,IEND)
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL GPRCP(NGPTOT,JKGLO,JKGLO+IEND-1,NFLEVG,ZQ,ZI,ZL,ZCP,ZR,ZKAP)
ENDDO
!$OMP END PARALLEL DO

!GM CALL GPRCP(NGPTOT,1,NGPTOT,NFLEVG,ZQ,ZI,ZL,ZCP,ZR,ZKAP)

IF (KDIR == 0) THEN
!$OMP PARALLEL DO PRIVATE(JL,JLEV)
  DO JL=1,NGPTOT
    DO JLEV=1,NFLEVG
      ZT(JL,JLEV)=ZR(JL,JLEV)*ZT(JL,JLEV)/RD
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSE
!$OMP PARALLEL DO PRIVATE(JL,JLEV)
  DO JL=1,NGPTOT
    DO JLEV=1,NFLEVG
      ZT(JL,JLEV)=RD*ZT(JL,JLEV)/ZR(JL,JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

CALL REESPE(NFLSUR,NFLEVG,SPT,ZT)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPECRTDM
