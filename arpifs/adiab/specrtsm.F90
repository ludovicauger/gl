SUBROUTINE SPECRTSM(KDIR)

!**** *SPECRTSM* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd) or
!                spectral coeffs of T from TV and Q

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd) or T

!**   Interface.
!     ----------
!        *CALL* *SPECRTSM(KDIR)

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
!         - one dummy argument less in SPEREE.
!         - ZREAL does not contain any longer polar value, non polar values
!           are stored from elements 1 to NGPTOTG of ZREAL.
!    R. El Khatib : 99-12-28 remove poles rows
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ   ,NGPTOTG
USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NFGPUA   ,&
            &NFLSUR   ,LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,&
            &LSPL     ,LSPI
USE YOMCST   , ONLY : RD
USE YOMGPUAB , ONLY : GPUABUF
USE YOMCT0   , ONLY : NPROC

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIR



REAL_B :: ZT(NBDYSZ), ZQ(NBDYSZ)
REAL_B :: ZL(NBDYSZ), ZI(NBDYSZ)
REAL_B :: ZCP (NDLON)
REAL_B :: ZR  (NDLON)
REAL_B :: ZKAP(NDLON)
REAL_B :: ZREAL(NGPTOTG,1)
INTEGER_M :: IFLDPT(1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, IFLP, INF, IROF, JGL, JLEV, JLON

LOGICAL :: LLCOM
INTEGER_M :: IDIMG, INFL, INFD(NPROC), IFLDOFF(NPROC)

INTERFACE
#include "extgpf.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.    COMPUTES SPECTRAL COEFFS OF 'TV' OR T
!              -------------------------------------

!     (One model level at a time, to avoid enormous arrays)

DO JLEV=1,NFLEVG
  IFLP=0
  CALL SPEREE(NFLSUR,1,SPT(JLEV,1),ZT)
  IF(LGPQ) THEN
    INF=1
    IBF=1
    IFLDPT(1)=IFLP+JLEV
    LLCOM=.FALSE.
    IDIMG=NGPTOTG
    INFL=1
    CALL EXTGPF(INF,GPUABUF,IFLDPT,IBF,ZREAL,INFL,IDIMG,INFD,IFLDOFF,LLCOM)
    IROF=0
    DO JGL=1,NDGL
      DO JLON=1,NLOEN(JGL)
        IROF=IROF+1
        ZQ(JLON+NSTAGP(JGL))=ZREAL(IROF,1)
      ENDDO
    ENDDO
    IFLP=IFLP+NFLEVG
  ELSE
    CALL SPEREE(NFLSUR,1,SPQ(JLEV,1),ZQ)
  ENDIF

  IF(LGPO3) IFLP=IFLP+NFLEVG

  IF(LGPL) THEN
    INF=1
    IBF=1
    IFLDPT(1)=IFLP+JLEV
    LLCOM=.FALSE.
    IDIMG=NGPTOTG
    INFL=1
    CALL EXTGPF(INF,GPUABUF,IFLDPT,IBF,ZREAL,INFL,IDIMG,INFD,IFLDOFF,LLCOM)
    IROF=0
    DO JGL=1,NDGL
      DO JLON=1,NLOEN(JGL)
        IROF=IROF+1
        ZL(JLON+NSTAGP(JGL))=ZREAL(IROF,1)
      ENDDO
    ENDDO
    IFLP=IFLP+NFLEVG
  ELSEIF(LSPL) THEN
    CALL SPEREE(NFLSUR,1,SPW(JLEV,1),ZL)
  ENDIF
  IF(LGPI) THEN
    INF=1
    IBF=1
    IFLDPT(1)=IFLP+JLEV
    LLCOM=.FALSE.
    IDIMG=NGPTOTG
    INFL=1
    CALL EXTGPF(INF,GPUABUF,IFLDPT,IBF,ZREAL,INFL,IDIMG,INFD,IFLDOFF,LLCOM)
    IROF=0
    DO JGL=1,NDGL
      DO JLON=1,NLOEN(JGL)
        IROF=IROF+1
        ZI(JLON+NSTAGP(JGL))=ZREAL(IROF,1)
      ENDDO
    ENDDO
  ELSEIF(LSPI) THEN
    CALL SPEREE(NFLSUR,1,SPS(JLEV,1),ZI)
  ENDIF
  DO JGL=1,NDGL
    CALL GPRCP(NDLON,1,NLOEN(JGL),1,ZQ(1+NSTAGP(JGL)),&
     &ZI(1+NSTAGP(JGL)),ZL(1+NSTAGP(JGL)),&
     &ZCP,ZR,ZKAP)
    IF (KDIR == 0) THEN
      DO JLON=1,NLOEN(JGL)
        ZT(JLON+NSTAGP(JGL))=ZR(JLON)*ZT(JLON+NSTAGP(JGL))/RD
      ENDDO
    ELSE
      DO JLON=1,NLOEN(JGL)
        ZT(JLON+NSTAGP(JGL))=RD*ZT(JLON+NSTAGP(JGL))/ZR(JLON)
      ENDDO
    ENDIF
  ENDDO
  CALL REESPE(NFLSUR,1,SPT(JLEV,1),ZT)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPECRTSM
