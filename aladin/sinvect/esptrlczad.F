      SUBROUTINE ESPTRLCZAD (PVIN,PVOUT,KWTRMIN,KWTRMAX)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX   ,NUMP     ,
     $                      NSEFRE   ,NS3D     ,NS2D
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPL4M

#ifdef DOC

!**** *ESPTRLCZAD*


!     Purpose.
!     --------
!           Truncate a spectral state vector.

!**   Interface.
!     ----------
!        *CALL* *ESPTRLCZAD*

!        Explicit arguments :
!        --------------------
!        PVIN  : FULL INPUT SPECTRAL ARRAY
!        PVOUT : TRUNCATED OUTPUT
!        KWTRMIN:LOWER LIMIT OF BAND-PASS (ELLIPTIC TOTAL WN)
!        KWTRMAX:UPPER LIMIT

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
!        Claude Fischer :                   *CNRM/GMAP*
!         after routine SPTRLCZTL

!     Modifications.
!     --------------
!        Original : 98-05-04
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
      REAL PVIN(NVADIM),PVOUT(NVADIM)

      REAL ZMASK(NSEFRE)


!     1. Determine mask that satisfy truncation criteria :
!        Truncate the state vector to spectral components with total
!        wave number k*: KWTRMIN < k* < KWTRMAX

!     - vorticity, divergence, temperature, humidity, and pressure 

      III=0
      ZMASK(:)=0.
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPL4M(IM)-1
          III=III+1
          IN=INT(JN/4)
          ZKSTAR=REAL(NMSMAX)*SQRT(
     $      REAL(IM)**2/REAL(NMSMAX)**2 +
     $      REAL(IN)**2/REAL(NSMAX)**2 )
          IKSTAR=INT(ZKSTAR)
          IF(IKSTAR.LT.KWTRMIN.OR.IKSTAR.GT.KWTRMAX) THEN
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
        IF(NVA3D(JFIE).EQ.1) THEN
          DO JNM=1,NSEFRE
            DO JLEV=1,NFLEVG
              IDIME=IDIME+1
              PVOUT(IDIME)=PVIN(IDIME)*ZMASK(JNM)
            ENDDO
          ENDDO
        ENDIF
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
        WRITE(NULOUT,'('' >> ERROR ESPTRLCZAD IDIME.NE.NVADIM'')')
        CALL ABOR1('ESPTRLCZAD: ABOR1 CALLED')
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPTRLCZAD
