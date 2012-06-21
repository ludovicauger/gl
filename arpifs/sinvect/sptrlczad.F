      SUBROUTINE SPTRLCZAD (PVIN,PVOUT,KWTRMIN,KWTRMAX)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSEFRE   ,NS3D     ,NS2D
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D

#ifdef DOC

!**** *SPTRLCZAD*


!     Purpose.
!     --------
!           Truncate a spectral state vector.

!**   Interface.
!     ----------
!        *CALL* *SPTRLCZAD*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-11-05
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-02-20 L. Isaksen - Simplified
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
      REAL PVIN(NVADIM),PVOUT(NVADIM)

      REAL ZMASK(NSEFRE)


!     1. Determine mask that satisfy truncation criteria :
!        Truncate the state vector to spectral components with total
!        wave number n: KWTRMIN < n < KWTRMAX

!     - vorticity, divergence, temperature, humidity, and pressure 

      III=0
      DO JN=0,NSMAX
        DO JM=-JN,JN
          III=III+1
          IF(JN.LT.KWTRMIN.OR.JN.GT.KWTRMAX) THEN
            ZMASK(III)=0.
          ELSE
            ZMASK(III)=1.
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!     2. Apply mask

      IDIME=0
      DO JFIE=1,NS3D
        DO JNM=1,NSEFRE
          DO JLEV=1,NFLEVG
            IF(NVA3D(JFIE,JLEV).EQ.1) THEN
              IDIME=IDIME+1
              PVOUT(IDIME)=PVIN(IDIME)*ZMASK(JNM)
            ENDIF
          ENDDO
        ENDDO
      ENDDO

      DO JFIE=1,NS2D
        IF(NVA2D(JFIE).EQ.1) THEN
          DO JNM=1,NSEFRE
            IDIME=IDIME+1
            PVOUT(IDIME)=PVIN(IDIME)*ZMASK(JNM)
          ENDDO
        ENDIF
      ENDDO

      IF(IDIME.NE.NVADIM) THEN
        WRITE(NULOUT,'('' >> ERROR SPTRLCZAD IDIME.NE.NVADIM'')')
        CALL ABOR1('SPTRLCZAD: ABOR1 CALLED')
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPTRLCZAD
