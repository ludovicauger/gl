      SUBROUTINE SC2WRF(LDIO,CDCONF,KGL1,KGL2,KSTAB,KLENB,
     &                  KFIELDS,PGA,PGPB,KLENGPB)

      USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NMEN
      USE YOMIOS   , ONLY : NIOFOU1  ,NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,
     &            NUBLDTCP
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMGT0B  , ONLY : NSTAGT1B ,MSTABF   ,NPNTGTB0
      USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2WRF* - write out Fourier data for scan 2

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SC2WRF(...)*

!        Explicit arguments :  LDIO   - .TRUE. if IO scheme
!        --------------------  CDCONF - configuration of work (see doc.)
!                              KGL1 - first row of latitude
!                              KGL2 - last row of latitude
!                              KSTAB - start addresses in Fourier buffer
!                              KLENB  - dimension of ZDFBUF
!                              KFIELDS- number of fields in PGA
!                              PGA  - gridpoint array
!                              PGPB   - fourier buffer
!                              KLENGPB - dimension of PGPB
!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------   MIOWRITE - write out buffer (MIO routine)


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-01
!        Modified : 93-04-01 M.Hamrud - local buffers, new conf.
!        Modified : 93-11-18 M.Hamrud - use only one Fourier buffer
!        Modified : 94-04-06 R. El Khatib - Full-POS configuration 'P'
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENB,KLENGPB
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(IN)  :: PGA(NPROMAG,KFIELDS)
      REAL   ,INTENT(OUT) :: PGPB(:)  
! === END OF INTERFACE BLOCK ===
      REAL ZDFBUF(KLENB)
      INTEGER LOC

!     ------------------------------------------------------------------


!*       1.    MAIN LOOP OVER LATITUDES.
!              -------------------------

      DO JGL=KGL1,KGL2

!     ------------------------------------------------------------------


!*       2.    COPY ALL VARIABLES FROM T+DT ARRAY.
!              -----------------------------------

        IF(CDCONF.EQ.'A') THEN
          ISTRIDE=NUBLDTCA
        ELSEIF(CDCONF.EQ.'B') THEN
          ISTRIDE=NUBLDTCB
        ELSEIF(CDCONF.EQ.'C') THEN
          ISTRIDE=NUBLDTCC
        ELSEIF(CDCONF.EQ.'P') THEN
          ISTRIDE=NUBLDTCP
        ELSE
          ISTRIDE=-999
          CALL ABOR1(' SC2WRF - UNKNOWN CONFIGURATION ')
        ENDIF

        IF(LDIO) THEN
          DO JM=0,NMEN(JGL)
            IR=2*JM+1+NSTABUF(JGL)
            II=IR+1
!DIR$     IVDEP
!OCL NOVREC
!CDIR VECTOR,NODEP
            DO JF=1,KFIELDS
              ZDFBUF(JM*ISTRIDE+2*JF-1) =PGA(IR,JF)
              ZDFBUF(JM*ISTRIDE+2*JF  ) =PGA(II,JF)
            ENDDO
          ENDDO
        ELSEIF(.NOT.LMESSP) THEN
          DO JM=0,NMEN(JGL)
            IR=2*JM+1+NSTABUF(JGL)
            II=IR+1
!DIR$    IVDEP
!OCL NOVREC
!CDIR VECTOR,NODEP
            DO JF=1,KFIELDS
              PGPB(KSTAB(JGL)+JM*ISTRIDE+2*JF-1) =PGA(IR,JF)
              PGPB(KSTAB(JGL)+JM*ISTRIDE+2*JF  ) =PGA(II,JF)
            ENDDO
          ENDDO
        ELSE
          DO JM=0,NMEN(JGL)
            IPROC=NPROCM(JM)
            IR=2*JM+1+NSTABUF(JGL)
            II=IR+1
!DIR$    IVDEP
!OCL NOVREC
            ISTA=(NSTAGT1B(MSTABF(IPROC))+NPNTGTB0(JM,JGL))*2*KFIELDS
!CDIR VECTOR,NODEP
            DO JF=1,KFIELDS
              PGPB(ISTA+2*JF-1) =PGA(IR,JF)
              PGPB(ISTA+2*JF  ) =PGA(II,JF)
            ENDDO
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!*       3.    WRITE OUT BUFFER.
!              -----------------
        IF(LDIO) THEN
          IZDFBUF=LOC(ZDFBUF)
          ILEN=(NMEN(JGL)+1)*ISTRIDE
          IREC=JGL
          CALL MIOWRITE(NIOFOU1,IREC,ILEN,IZDFBUF,'WAIT')
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2WRF
