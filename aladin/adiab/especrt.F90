SUBROUTINE ESPECRT(KDIR)

!**** *ESPECRT* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd) or
!                spectral coeffs of T from TV and Q

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd) or T

!**   Interface.
!     ----------
!        *CALL* *ESPECRT(KDIR)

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
!       M. Szczech CNRM/GMAP stage (based on SPECRTDM) 

!     Modifications.
!     --------------
!        Original : 01-03-20
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    O.Spaniel    : 03-04-15 cleaning-a same named entity from modules 
!    C. Fischer   : 03-03-01 Corrected call to ereespe
!    R. Ajjaji    : 03-05-19 correct OpenMP directives for IBM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
USE YOMGEM   , ONLY : NGPTOT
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

CALL ESPEREE(NFLSUR,NFLEVG,SPT,ZT)
IF(LGPQ) THEN
!$OMP PARALLEL DO &
!$OMP& PRIVATE(JKGLO,IST,IEND,IOFF,ZGPP,JLEV,JL)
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
  CALL ESPEREE(NFLSUR,NFLEVG,SPQ,ZQ)
ENDIF
IF(LGPL) THEN
!$OMP PARALLEL DO &
!$OMP& PRIVATE(JKGLO,IST,IEND,IOFF,ZGPP,JLEV,JL)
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
  CALL ESPEREE(NFLSUR,NFLEVG,SPW,ZL)
ENDIF
IF(LGPI) THEN
!$OMP PARALLEL DO &
!$OMP& PRIVATE(JKGLO,IST,IEND,IOFF,ZGPP,JLEV,JL)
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
  CALL ESPEREE(NFLSUR,NFLEVG,SPS,ZI)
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

CALL EREESPE(NFLSUR,NFLEVG,SPT,ZT)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPECRT
