SUBROUTINE SC2WRF(LDIO,CDCONF,KGL1,KGL2,KSTAB,KLENB,KFIELDS,PGA,PGPB,KLENGPB,&
      &  KFFIELDS)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NMEN
USE YOMIOS   , ONLY : NIOFOU1  ,NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,NUBLDTCP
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
!                              KFFIELDS -  dimension for max number of fields 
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
!        =99-03-29= Deborah Salmond  JUMP in FTDIR changed to 1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



CHARACTER*1 CDCONF
LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KFFIELDS
INTEGER_M,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENB,KLENGPB
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
REAL_B   ,INTENT(IN)  :: PGA(KFFIELDS,NPROMAG)
REAL_B   ,INTENT(OUT) :: PGPB(:)
! === END OF INTERFACE BLOCK ===
REAL_B :: ZDFBUF(KLENB)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, ILEN, IPROC, IR, IREC, ISTA, ISTRIDE, IZDFBUF, JF, JGL, JM


!     ------------------------------------------------------------------


!*       1.    MAIN LOOP OVER LATITUDES.
!              -------------------------

IF (LDIO.OR..NOT.LMESSP) THEN

  DO JGL=KGL1,KGL2

!     ------------------------------------------------------------------


!*       2.    COPY ALL VARIABLES FROM T+DT ARRAY.
!              -----------------------------------

    IF(CDCONF == 'A') THEN
      ISTRIDE=NUBLDTCA
    ELSEIF(CDCONF == 'B') THEN
      ISTRIDE=NUBLDTCB
    ELSEIF(CDCONF == 'C') THEN
      ISTRIDE=NUBLDTCC
    ELSEIF(CDCONF == 'P') THEN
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
          ZDFBUF(JM*ISTRIDE+2*JF-1) =PGA(JF,IR)
          ZDFBUF(JM*ISTRIDE+2*JF  ) =PGA(JF,II)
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
          PGPB(KSTAB(JGL)+JM*ISTRIDE+2*JF-1) =PGA(JF,IR)
          PGPB(KSTAB(JGL)+JM*ISTRIDE+2*JF  ) =PGA(JF,II)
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

ELSE

!$OMP PARALLEL PRIVATE(JGL,JM,IPROC,IR,II,ISTA,JF)
!$OMP DO SCHEDULE(STATIC,1)
  DO JGL=KGL1,KGL2
    DO JM=0,NMEN(JGL)
      IPROC=NPROCM(JM)
      IR=2*JM+1+NSTABUF(JGL)
      II=IR+1
!DIR$    IVDEP
!OCL NOVREC
      ISTA=(NSTAGT1B(MSTABF(IPROC))+NPNTGTB0(JM,JGL))*2*KFIELDS
!CDIR VECTOR,NODEP
      DO JF=1,KFIELDS
        PGPB(ISTA+2*JF-1) =PGA(JF,IR)
        PGPB(ISTA+2*JF  ) =PGA(JF,II)
      ENDDO
    ENDDO
  ENDDO
!$OMP END DO
!$OMP END PARALLEL

ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2WRF
