      SUBROUTINE SC2RDFTCB(LDIO,KFIELDS,KSTADR,KSTGB,KSTRIDE
     &                    ,KLENGPB,KLENB,KPROMA,KNMEN,PGPB,PIFBUF,PREEL)
#ifdef DOC

!**** *SC2RDFTCB* - Copy data from IO buffer into grid-point array
!                   Version of SC2RDFB without common blocks, can be used
!                   for a geometry different from the model geometry.

!     Purpose.
!     --------
!        To Copy data from IO buffer into grid-point array.
!        Alternetivly copy from fourier buffer to grid-point array.

!**   Interface.  *SC2RDFTCB(...)
!     ----------


!        Explicit arguments :
!        --------------------
!          INPUT:
!            LDIO        - .TRUE. if IO scheme.
!            KFIELDS     - number of fields to be copied.
!            KSTADR      - start adress in grid-point array.
!            KSTGB       - start adress in Fourier buffer.
!            KSTRIDE     - buffer stride.
!            KLENGPB     - dimension of PGPB.
!            KLENB       - first dimension of PIFBUF.
!            KPROMA      - first dimension of grid-point arrays.
!            KNMEN       - zonal truncation.
!            PGPB        - fourier buffer.
!            PIFBUF      - IO buffer.

!          OUTPUT:
!            PREEL       - grid point buffer.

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
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into SC2RDFTCB.
!          - put all necessary common variables into dummy arguments
!            to allow use of this routine with a truncation different
!            from the model one.
!          - rewriting according to F90 norms.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELDS,KSTADR,KSTGB,KSTRIDE,KLENGPB
      INTEGER,INTENT(IN)  :: KLENB
      REAL   ,INTENT(IN)  :: PGPB(KLENGPB)
      REAL   ,INTENT(IN)  :: PIFBUF(KLENB)
!     OUTPUT:
      REAL   ,INTENT(OUT) :: PREEL(KPROMA,KFIELDS)
!     Interface not yet coded.

!     ------------------------------------------------------------------

!*       1.        COPY FROM BUFFER TO GRID-POINT ARRAY.
!                  -------------------------------------

      IF(.NOT.LDIO) THEN

!*       1.1   NOT IO-SCHEME

        DO JM=0,KNMEN
          IR=2*JM+1+KSTADR
          II=2*JM+2+KSTADR
          DO JF=1,KFIELDS
            PREEL(IR,JF)=PGPB(KSTGB+JM*KSTRIDE+2*JF-1)
            PREEL(II,JF)=PGPB(KSTGB+JM*KSTRIDE+2*JF  )
          ENDDO
        ENDDO

      ELSE

!*       1.2    IO-SCHEME

        DO JM=0,KNMEN
          IR=2*JM+1+KSTADR
          II=2*JM+2+KSTADR
          DO JF=1,KFIELDS
            PREEL(IR,JF)=PIFBUF(JM*KSTRIDE+2*JF-1)
            PREEL(II,JF)=PIFBUF(JM*KSTRIDE+2*JF  )
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2RDFTCB


