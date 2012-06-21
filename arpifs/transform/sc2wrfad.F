      SUBROUTINE SC2WRFAD(LDIO,CDCONF,KGL1,KGL2,KSTAB,KLENB,
     &                  KFIELDS,PGA,PGPB,KLENGPB)

      USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NMEN
      USE YOMIOS   , ONLY : NIOFOU1  ,NUBLDTCA ,NUBLDTCB
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMGT0B  , ONLY : NSTAGT1B ,MSTABF   ,NPNTGTB0
      USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2WRFAD* - write out Fourier data for scan 2

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SC2WRFAD(...)*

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
!     ----------   MIOREAD  - read  in  buffer (MIO routine)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original  : 91-10-01
!        M. Hamrud : 93-11-19 Use only one Fourier file
!        L. Isaksen: 96-02-20 Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENB,KLENGPB
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(OUT) :: PGA(NPROMAG,KFIELDS)
      REAL   ,INTENT(IN)  :: PGPB(:)  
! === END OF INTERFACE BLOCK ===
      REAL ZDFBUF(KLENB)
      INTEGER LOC

!     ------------------------------------------------------------------


!*       1.    MAIN LOOP OVER LATITUDES.
!              -------------------------

      DO JGL=KGL1,KGL2


!     ------------------------------------------------------------------

!*       3.    WRITE OUT BUFFER.
!              -----------------

        IREC=JGL
        IF(LDIO) THEN
          ILEN=0
          IZBUF=LOC(ZDFBUF)
          CALL MIOREAD(NIOFOU1,IREC,ILEN,IZBUF,'WAIT')
        ENDIF

!     ------------------------------------------------------------------


!*       2.    COPY ALL VARIABLES FROM T+DT ARRAY.
!              -----------------------------------

        IOFF=1
        IF(CDCONF.EQ.'A') THEN
          ISTRIDE=NUBLDTCA
        ELSEIF(CDCONF.EQ.'B') THEN
          ISTRIDE=NUBLDTCB
        ELSE
          ISTRIDE=-999
          CALL ABOR1(' SC2WRFAD - UNKNOWN CONFIGURATION ')
        ENDIF

        IF(LDIO) THEN
          DO JM=0,NMEN(JGL)
            IR=2*JM+1+NSTABUF(JGL)
            II=2*JM+2+NSTABUF(JGL)
            DO JF=1,KFIELDS
              PGA(IR,JF)=ZDFBUF(JM*ISTRIDE+2*JF-1)
              PGA(II,JF)=ZDFBUF(JM*ISTRIDE+2*JF  )
            ENDDO
          ENDDO
        ELSEIF(.NOT.LMESSP) THEN
          DO JM=0,NMEN(JGL)
            IR=2*JM+1+NSTABUF(JGL)
            II=2*JM+2+NSTABUF(JGL)
            DO JF=1,KFIELDS
              PGA(IR,JF)=PGPB(KSTAB(JGL)+JM*ISTRIDE+2*JF-1)
              PGA(II,JF)=PGPB(KSTAB(JGL)+JM*ISTRIDE+2*JF  )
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
            DO JF=1,KFIELDS
              PGA(IR,JF)=PGPB(ISTA+2*JF-1)
              PGA(II,JF)=PGPB(ISTA+2*JF  )
            ENDDO
          ENDDO
        ENDIF


      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2WRFAD
