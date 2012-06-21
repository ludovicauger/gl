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
!         - one dummy argument less in CALL SPEREEDM.
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LIOGPUA
      USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
      USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ
      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA   ,NFGPUA   ,
     &            NFLSUR   ,LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,
     &            LSPL     ,LSPI
      USE YOMCST   , ONLY : RD
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)

      REAL ZT(NGPTOT,NFLEVG)
      REAL ZQ(NGPTOT,NFLEVG)
      REAL ZL(NGPTOT,NFLEVG)
      REAL ZI(NGPTOT,NFLEVG)
      REAL ZCP (NGPTOT,NFLEVG)
      REAL ZR  (NGPTOT,NFLEVG)
      REAL ZKAP(NGPTOT,NFLEVG)
      REAL ZGPP(NPROMA,NFGPUA)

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

      CALL SPEREEDM(NFLSUR,NFLEVG,SPT,ZT)
      IF(LGPQ) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          IST =1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IOFF=JKGLO
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &     ,GPUABUF,NLENGUB,NSTAGUB(IPCT),JKGLO,LIOGPUA
     &     ,IST,IEND,NPCKFGU,NEXPBGU,ZGPP)
          DO JLEV=1,NFLEVG
            DO JL=IST,IEND
              ZQ(JL+IOFF-1,JLEV)=ZGPP(JL,IGPQ+JLEV)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        CALL SPEREEDM(NFLSUR,NFLEVG,SPQ,ZQ)
      ENDIF   
      IF(LGPL) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          IST =1
          IOFF=JKGLO
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &     ,GPUABUF,NLENGUB,NSTAGUB(IPCT),JKGLO,LIOGPUA
     &     ,IST,IEND,NPCKFGU,NEXPBGU,ZGPP)
          DO JLEV=1,NFLEVG
            DO JL=IST,IEND
              ZL(JL+IOFF-1,JLEV)=ZGPP(JL,IGPL+JLEV)
            ENDDO
          ENDDO
        ENDDO
      ELSEIF(LSPL) THEN
        CALL SPEREEDM(NFLSUR,NFLEVG,SPW,ZL)
      ENDIF   
      IF(LGPI) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          IOFF=JKGLO
          IST =1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &     ,GPUABUF,NLENGUB,NSTAGUB(IPCT),JKGLO,LIOGPUA
     &     ,IST,IEND,NPCKFGU,NEXPBGU,ZGPP)
          DO JLEV=1,NFLEVG
            DO JL=IST,IEND
              ZI(JL+IOFF-1,JLEV)=ZGPP(JL,IGPI+JLEV)
            ENDDO
          ENDDO
        ENDDO
      ELSEIF(LSPI) THEN
        CALL SPEREEDM(NFLSUR,NFLEVG,SPS,ZI)
      ENDIF  
 
      
      CALL GPRCP(NGPTOT,1,NGPTOT,NFLEVG,ZQ,ZI,ZL,ZCP,ZR,ZKAP)
      IF (KDIR.EQ.0) THEN
        ZT(:,:)=ZR(:,:)*ZT(:,:)/RD
      ELSE
        ZT(:,:)=RD*ZT(:,:)/ZR(:,:)
      ENDIF

      CALL REESPEDM(NFLSUR,NFLEVG,SPT,ZT)


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPECRTDM
