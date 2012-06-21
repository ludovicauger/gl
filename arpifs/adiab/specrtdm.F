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
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LIOGPUA
      USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
      USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ
      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA   ,NFGPUA   ,
     &            NFLSUR   ,LGPQ     ,LGPL     ,LGPI     ,LSPL     ,LSPI
      USE YOMCST   , ONLY : RD
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)

      REAL ZT(NPROMA,NFLEVG,(NBDYSZ-1)/NPROMA+1)
      REAL ZQ(NPROMA,NFLEVG,(NBDYSZ-1)/NPROMA+1)
      REAL ZL(NPROMA,NFLEVG,(NBDYSZ-1)/NPROMA+1)
      REAL ZI(NPROMA,NFLEVG,(NBDYSZ-1)/NPROMA+1)
      REAL ZCP (NPROMA,NFLEVG)
      REAL ZR  (NPROMA,NFLEVG)
      REAL ZKAP(NPROMA,NFLEVG)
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
      IF(LGPL)THEN
        IGPL=IFLP
        IFLP=IFLP+NFLEVG
      ENDIF
      IF(LGPI)THEN
        IGPI=IFLP
        IFLP=IFLP+NFLEVG
      ENDIF

      CALL SPEREESM(NFLSUR,NFLEVG,SPT,ZT,.FALSE.)
      IF(LGPQ) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          IST =1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &     ,GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JKGLO-1)*NFGPUA,LIOGPUA
     &     ,IST,IEND,NPCKFGU,NEXPBGU,ZGPP)
          DO JLEV=1,NFLEVG
            DO JL=IST,IEND
              ZQ(JL,JLEV,IBL)=ZGPP(JL,IGPQ+JLEV)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        CALL SPEREESM(NFLSUR,NFLEVG,SPQ,ZQ,.FALSE.)
      ENDIF   
      IF(LGPL) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          IST =1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &     ,GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JKGLO-1)*NFGPUA,LIOGPUA
     &     ,IST,IEND,NPCKFGU,NEXPBGU,ZGPP)
          DO JLEV=1,NFLEVG
            DO JL=IST,IEND
              ZL(JL,JLEV,IBL)=ZGPP(JL,IGPL+JLEV)
            ENDDO
          ENDDO
        ENDDO
      ELSEIF(LSPL) THEN
        CALL SPEREESM(NFLSUR,NFLEVG,SPW,ZL,.FALSE.)
      ENDIF   
      IF(LGPI) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          IST =1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &     ,GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JKGLO-1)*NFGPUA,LIOGPUA
     &     ,IST,IEND,NPCKFGU,NEXPBGU,ZGPP)
          DO JLEV=1,NFLEVG
            DO JL=IST,IEND
              ZI(JL,JLEV,IBL)=ZGPP(JL,IGPI+JLEV)
            ENDDO
          ENDDO
        ENDDO
      ELSEIF(LSPI) THEN
        CALL SPEREESM(NFLSUR,NFLEVG,SPS,ZI,.FALSE.)
      ENDIF   
      DO JKGLO=1,NGPTOT,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        IST =1
        IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        CALL GPRCP(NPROMA,IST,IEND,NFLEVG,ZQ(1,1,IBL),
     &   ZI(1,1,IBL),ZL(1,1,IBL),
     &   ZCP,ZR,ZKAP)
        DO JLEV=1,NFLEVG
          IF (KDIR.EQ.0) THEN
            DO JL=IST,IEND
              ZT(JL,JLEV,IBL)=ZR(JL,JLEV)*ZT(JL,JLEV,IBL)/RD
            ENDDO
          ELSE
            DO JL=IST,IEND
              ZT(JL,JLEV,IBL)=RD*ZT(JL,JLEV,IBL)/ZR(JL,JLEV)
            ENDDO
          ENDIF
        ENDDO
      ENDDO
      CALL REESPESM(NFLSUR,NFLEVG,SPT,ZT)


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPECRTDM
