      SUBROUTINE SC2RDFB(LDIO,KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB,
     &                   PREEL,PGPB,PIFBUF,KLENB)

      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NPROMAG
      USE YOMGEM   , ONLY : NMEN
      USE YOMGT0B  , ONLY : NSTAGT0B ,MSTABF   ,NPNTGTB0
      USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2RDFB* - Copy data from IO buffer into grid-point array

!     Purpose.
!     --------
!        To Copy data from IO buffer into grid-point array.
!        Alternetivly copy from fourier buffer to grid-point array.

!**   Interface.  *SC2RDFB(...)
!     ----------


!        Explicit arguments :  LDIO  - .TRUE. if IO scheme
!        --------------------  KFIELDS - number of fields to be copied
!                              KSTADR - start adress in grid-point array
!                              KSTGB - start adress in Fourier buffer
!                              KSTRIDE - buffer stride
!                              KLENGPB - dimension of PGPB
!                              PREEL - grid point buffer
!                              PGPB   - fourier buffer
!                              PIFBUF - IO buffer
!                              KLENB  - first dimension of PIFBUF

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-01
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB
      INTEGER,INTENT(IN)  :: KLENB
      REAL   ,INTENT(IN)  :: PIFBUF(KLENB)
      REAL   ,INTENT(IN)  :: PGPB(:)
      REAL   ,INTENT(OUT) :: PREEL(NPROMAG,KFIELDS)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.        COPY FROM BUFFER TO GRID-POINT ARRAY.
!                  -------------------------------------


!*       1.1   NOT IO-SCHEME

      IF(.NOT.LDIO.AND..NOT.LMESSP) THEN
        DO JM=0,NMEN(KLAT)
          IR=2*JM+1+KSTADR
          II=2*JM+2+KSTADR
          DO JF=1,KFIELDS
            PREEL(IR,JF)=PGPB(KSTGB+JM*KSTRIDE+2*JF-1)
            PREEL(II,JF)=PGPB(KSTGB+JM*KSTRIDE+2*JF  )
          ENDDO
        ENDDO

!*       1.2    IO-SCHEME

      ELSEIF(.NOT.LMESSP) THEN
        DO JM=0,NMEN(KLAT)
          IR=2*JM+1+KSTADR
          II=2*JM+2+KSTADR
          DO JF=1,KFIELDS
            PREEL(IR,JF)=PIFBUF(JM*KSTRIDE+2*JF-1)
            PREEL(II,JF)=PIFBUF(JM*KSTRIDE+2*JF  )
          ENDDO
        ENDDO

!*       1.3    DISTRIBUTED MEMORY

      ELSE
        DO JM=0,NMEN(KLAT)
          IPROC = NPROCM(JM)
          IR=2*JM+1+KSTADR
          II=2*JM+2+KSTADR
          ISTA=(NSTAGT0B(MSTABF(IPROC))+NPNTGTB0(JM,KLAT))*2*KFIELDS
          DO JF=1,KFIELDS
            PREEL(IR,JF)=PGPB(ISTA+2*JF-1)
            PREEL(II,JF)=PGPB(ISTA+2*JF  )
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2RDFB
