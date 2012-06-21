SUBROUTINE SC2RDFB(LDIO,KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB,&
                   &PREEL,PGPB,PIFBUF,KLENB,KFFIELDS)

#include "tsmbkind.h"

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
!                              KFFIELDS -  dimension for max number of fields 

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
!        =99-03-29= Deborah Salmond  JUMP in FTINV changed to 1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB
INTEGER_M,INTENT(IN)  :: KFFIELDS
INTEGER_M,INTENT(IN)  :: KLENB
REAL_B   ,INTENT(IN)  :: PIFBUF(KLENB)
REAL_B   ,INTENT(IN)  :: PGPB(:)
REAL_B   ,INTENT(OUT) :: PREEL(KFFIELDS,NPROMAG)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, IPROC, IR, ISTA, JF, JM


!     ------------------------------------------------------------------

!*       1.        COPY FROM BUFFER TO GRID-POINT ARRAY.
!                  -------------------------------------


!*       1.1   NOT IO-SCHEME

IF(.NOT.LDIO.AND..NOT.LMESSP) THEN
  DO JM=0,NMEN(KLAT)
    IR=2*JM+1+KSTADR
    II=2*JM+2+KSTADR
    DO JF=1,KFIELDS
      PREEL(JF,IR)=PGPB(KSTGB+JM*KSTRIDE+2*JF-1)
      PREEL(JF,II)=PGPB(KSTGB+JM*KSTRIDE+2*JF  )
    ENDDO
  ENDDO

!*       1.2    IO-SCHEME

ELSEIF(.NOT.LMESSP) THEN
  DO JM=0,NMEN(KLAT)
    IR=2*JM+1+KSTADR
    II=2*JM+2+KSTADR
    DO JF=1,KFIELDS
      PREEL(JF,IR)=PIFBUF(JM*KSTRIDE+2*JF-1)
      PREEL(JF,II)=PIFBUF(JM*KSTRIDE+2*JF  )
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
      PREEL(JF,IR)=PGPB(ISTA+2*JF-1)
      PREEL(JF,II)=PGPB(ISTA+2*JF  )
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2RDFB
