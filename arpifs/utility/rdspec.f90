      SUBROUTINE RDSPEC(LDKEEP)

!**** *RDSPEC*  - read  spectral arrays

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *RDSPEC

!        Explicit arguments : 
!        --------------------
!                  LDKEEP : If .T. then do not deallocate SPAxSAVE


!        Implicit arguments :      None.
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
!        M.Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-11-18
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 98-02-17 R. El Khatib Conditionnal allocation of SPA3 +case aladin
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LIOSPEC  ,LELAM
      USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA3SAVE ,SPA2SAVE
      USE YOMIOS   , ONLY : NIOSPEC

      IMPLICIT LOGICAL(L)
      REAL ZSPA3B(((NFLSUR*NSPEC2*NS3D-1)/512+1)*512)
      REAL ZSPA2B(((       NSPEC2*NS2D-1)/512+1)*512)
      INTEGER LOC

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPECTRAL ARRAYS
!              ------------------------

      IF (.NOT.ALLOCATED(SPA3)) THEN
        CALL SUALSPA
      ENDIF


!*       2.    OPEN FILES
!              ----------

      IF(LIOSPEC) THEN
        IMAXRECS=2
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOSPEC,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOSPEC,-1,0,IMAXRECS,0,0)

!     ------------------------------------------------------------------

!*       3.    READ  SPECTRAL DATA
!              -------------------

        IREC=1
        IB   = LOC(ZSPA3B)
        ILEN=0
        CALL MIOREAD (NIOSPEC,IREC,ILEN,IB,'WAIT')
        IREC=2
        IB   = LOC(ZSPA2B)
        ILEN=0
        CALL MIOREAD (NIOSPEC,IREC,ILEN,IB,'WAIT')

        II=0         
        DO JVAR=1,NS3D
          DO JNM=1,NSPEC2
            DO JLEV=1,NFLSUR
              II=II+1
              SPA3(JLEV,JNM,JVAR)=ZSPA3B(II)
            ENDDO
          ENDDO
        ENDDO      

        II=0         
        DO JVAR=1,NS2D
          DO JNM=1,NSPEC2
            II=II+1
            SPA2(JNM,JVAR)=ZSPA2B(II)
          ENDDO
        ENDDO      

!     ------------------------------------------------------------------

!*       4.    COPY  SPECTRAL DATA
!              -------------------

      ELSE
        SPA3(:,:,:)=SPA3SAVE(:,:,:)
        SPA2(:,:)=SPA2SAVE(:,:)
        IF (.NOT.LDKEEP) DEALLOCATE(SPA3SAVE,SPA2SAVE)
      ENDIF  

!     ------------------------------------------------------------------

!*       5.    COPY ALADIN MEAN WIND
!              ---------------------

      IF (LELAM) THEN
        CALL EUVCOPY(.TRUE.)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDSPEC

