      SUBROUTINE SC2RDFBAD(LDIO,KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,
     &                     KLENGPB,PREEL,PGPB,PIFBUF,KLENB)

      USE YOMDIM   , ONLY : NPROMAG  ,NFLTGT
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NMEN
      USE YOMGT0B  , ONLY : NSTAGT0B ,MSTABF   ,NPNTGTB0
      USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2RDFBAD* - Copy data from IO buffer into grid-point array

!     Purpose.
!     --------
!        To Copy data from IO buffer into grid-point array.
!        Alternetivly copy from fourier buffer to grid-point array.

!**   Interface.  *SC2RDFBAD(....)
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
!        Original  : 91-10-01
!        L.Isaksen : 96-02-20 Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB
      INTEGER,INTENT(IN)  :: KLENB
      REAL   ,INTENT(OUT) :: PIFBUF(KLENB)
      REAL   ,INTENT(OUT) :: PGPB(:)
      REAL   ,INTENT(IN)  :: PREEL(NPROMAG,KFIELDS)
      END SUBROUTINE SC2RDFBAD
