      SUBROUTINE ESPECRT

!**** *ESPECRT* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd)

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd)

!**   Interface.
!     ----------
!        *CALL* *ESPECRT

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
!        P. Le Moigne CNRM/GMAP/EXT (based on SPECRT)

!     Modifications.
!     --------------
!        Original : 95-02-20
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LIOGPUA  ,LMESSP
      USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
      USE YOMGEM   , ONLY : NLOEN
      USE YOMDIM   , ONLY : NDGL     ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NDLSM    ,NFLEVG   ,NFGPUA   ,NFLSUR   ,LGPQ     ,
     &            LGPL     ,LGPI     ,LSPL     ,LSPI
      USE YOMCST   , ONLY : RD
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)

      REAL ZT(0:NDLSM,NDGSAG:NDGENG), ZQ(0:NDLSM,NDGSAG:NDGENG)
      REAL ZL(0:NDLSM,NDGSAG:NDGENG), ZI(0:NDLSM,NDGSAG:NDGENG)
      REAL ZCP(NDLON), ZR(NDLON), ZKAP(NDLON),ZREAL(NDLON*(NDGL+2),1)
      INTEGER IFLDPT(1)
!     ------------------------------------------------------------------

!*       1.    COMPUTES SPECTRAL COEFFS OF 'TV'
!              --------------------------------

!     (One model level at a time, to avoid enormous arrays)
      IF (LMESSP) THEN

!       Not yet prepared for message passing option

        CALL ABOR1('ESPECRT: ABOR1 CALLED DUE TO LMESSP')
        CALL ESPECRTDM
      ELSE
        DO JLEV=1,NFLEVG
          IFLP=0
          CALL ESPEREESM(NFLSUR,1,SPT(JLEV,1),ZT)
          IF(LGPQ) THEN
            INF=1
            IBF=1
            IFLDPT(1)=IFLP+JLEV
            CALL EXTGPF(INF,NFGPUA,NIOGPUA,1,1,LIOGPUA,
     &       GPUABUF,NLENGUB,NSTAGUB,IFLDPT,IBF,
     &       NPCKFGU,NEXPBGU,ZREAL)
            IROF=NLOEN(1)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                IROF=IROF+1
                ZQ(JLON,JGL)=ZREAL(IROF,1)
              ENDDO
            ENDDO
            IFLP=IFLP+NFLEVG
          ELSE
            CALL ESPEREESM(NFLSUR,1,SPQ(JLEV,1),ZQ)
          ENDIF
          IF(LGPL) THEN
            INF=1
            IBF=1
            IFLDPT(1)=IFLP+JLEV
            CALL EXTGPF(INF,NFGPUA,NIOGPUA,1,1,LIOGPUA,
     &       GPUABUF,NLENGUB,NSTAGUB,IFLDPT,IBF,
     &       NPCKFGU,NEXPBGU,ZREAL)
            IROF=NLOEN(1)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                IROF=IROF+1
                ZL(JLON,JGL)=ZREAL(IROF,1)
              ENDDO
            ENDDO
            IFLP=IFLP+NFLEVG
          ELSEIF(LSPL) THEN
            CALL ESPEREESM(NFLSUR,1,SPW(JLEV,1),ZL)
          ENDIF
          IF(LGPI) THEN
            INF=1
            IBF=1
            IFLDPT(1)=IFLP+JLEV
            CALL EXTGPF(INF,NFGPUA,NIOGPUA,1,1,LIOGPUA,
     &       GPUABUF,NLENGUB,NSTAGUB,IFLDPT,IBF,
     &       NPCKFGU,NEXPBGU,ZREAL)
            IROF=NLOEN(1)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                IROF=IROF+1
                ZI(JLON,JGL)=ZREAL(IROF,1)
              ENDDO
            ENDDO
          ELSEIF(LSPI) THEN
            CALL ESPEREESM(NFLSUR,1,SPS(JLEV,1),ZI)
          ENDIF
          DO JGL=1,NDGL
            CALL GPRCP(NDLON,1,NLOEN(JGL),1,ZQ(1,JGL),ZI(1,JGL),ZL(1,
     &       JGL)
     &       ,ZCP,ZR,ZKAP)
            DO JLON=1,NLOEN(JGL)
              ZT(JLON,JGL)=ZR(JLON)*ZT(JLON,JGL)/RD
            ENDDO
          ENDDO
          CALL EREESPESM(NFLSUR,1,SPT(JLEV,1),ZT)
        ENDDO

!       --------------------------------------------------------------

      ENDIF

      RETURN
      END SUBROUTINE ESPECRT
