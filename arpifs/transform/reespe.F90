SUBROUTINE REESPE(KFLSUR,KFIELD,PSPEC,PREEL)

!**** *REESPE* -Direct transform to Spherical harmonics

!     Purpose.
!     --------
!     Direct transform from grid-point to spectral space.

!**   Interface.
!     ----------
!        *CALL* *REESPE(KFLSUR,KFIELD,PSPEC,PREEL)

!        Explicit arguments :
!        --------------------
!           KFLSUR   : first dimension of PSPEC
!           KFIELD   : number of fields to be transformed
!           PSPEC    : spectral array (output)
!           PREEL    : grid point array (input)

!        Implicit arguments :
!        --------------------
!        None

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 95-07-07 G. Mozdzynski - support distributed memory
!        =99-03-29= Deborah Salmond  JUMP in FTINV changed to 1
!        Modified : 99-05-28  D.Salmond - Optimise copies in trltom/trmtol. 
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGLL    ,NDLSUR   ,NPROMA   ,&
            &NPROMAG  ,NSPEC2   ,NLED1    ,NLED2    ,NLED3    ,NLED4    ,&
            &NUMP     ,NGPBLKS  ,NSMAX
USE YOMCT0   , ONLY : NFFTCR   ,NPRGPEW  ,NPRTRW   ,NPRTRV   ,LMESSP    ,&
            &LIOLPOL
USE YOMFFT   , ONLY : NFFTW    ,TRIGS    ,NFAX
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ   ,NSTAGP   ,NLOEN    ,NMEN
USE YOMGT0B  , ONLY : NLENGT1B1,NSTAGT1B
USE YOMLAP   , ONLY : MYMS
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP  ,NIOLPOL
USE YOMMP    , ONLY : MYSETV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLSUR


REAL_B :: PSPEC(KFLSUR,NSPEC2)
REAL_B :: PREEL(NBDYSZ,KFIELD)
REAL_B :: ZBLOCKS(NPROMA,KFIELD,NGPBLKS)
REAL_B :: ZREEL(NPROMAG*((KFIELD-1)/MIN(NPRGPEW,NPRTRV)+1))
REAL_B :: ZWORK(NDLSUR*NFFTW*NFFTCR)
REAL_B :: ZBUF(NLENGT1B1*2*KFIELD)
REAL_B :: ZBUF1(NLENGT1B1*2*KFIELD)
REAL_B :: ZLEPO(NLED3,0:NLED1)
REAL_B :: ZSIA(NLED2,0:NLED1)
REAL_B :: ZAIA(NLED2,0:NLED1)
REAL_B :: ZOA(NLED4,2*KFIELD)
REAL_B :: ZLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: ZIOBUF(1,NDGL)
INTEGER_M :: IFLD(2,NPRTRV)
INTEGER_M :: IVAR(NPRTRV)
INTEGER_M :: INUMLF(NPRTRV)
CHARACTER*1 CLCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCK, IBUFLEN, ICOLFLDS, ICOUNT, IENDROWL,&
             &IFC, IFIRST, IFLDPP, IKBEG, IKEND, ILAST, &
             &ILATFLDS, ILENB, IM, IPTR, IREST, IROF, ISTROWL, &
             &IWORK, IZBUFLEN, JFLD, JK, JK1, JMLOC, JROCB, JM, JGL
INTEGER_M :: IFFIELDS, IMAXRECS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLIO


INTERFACE
#include "sc2wrf.h"
#include "trltom.h"
#include "prfi2b.h"
#include "updspb.h"
END INTERFACE


!  Initialisation

IF (LMESSP) THEN
  IFFIELDS=((KFIELD-1)/MIN(NPRGPEW,NPRTRV)+1)

  IF( KFIELD == 1 )THEN
    DO JROCB=1,NPRTRV-1
      INUMLF(JROCB)=0
    ENDDO
    INUMLF(NPRTRV)=1
  ELSE
    IFLDPP=KFIELD/NPRTRV
    IREST=KFIELD-IFLDPP*NPRTRV
    DO JROCB=1,NPRTRV
      IF( JROCB <= IREST )THEN
        INUMLF(JROCB)=IFLDPP+1
      ELSE
        INUMLF(JROCB)=IFLDPP
      ENDIF
    ENDDO
  ENDIF
  IPTR=1
  DO JROCB=1,NPRTRV
    IFLD(1,JROCB)=IPTR
    IFLD(2,JROCB)=IPTR+INUMLF(JROCB)-1
    IPTR=IPTR+INUMLF(JROCB)
    IVAR(JROCB)=1
  ENDDO
  ILATFLDS=INUMLF(MYSETV)
  ICOLFLDS=KFIELD
ELSE
  ILATFLDS=KFIELD
  IFFIELDS=KFIELD
ENDIF
IWORK=NDLSUR*NFFTW*NFFTCR
ISTROWL=1
IENDROWL=NDGLL
IZBUFLEN=NLENGT1B1*2*KFIELD
LLIO=.FALSE.
ILENB=1
CLCONF='A'

!     Transform from (ngptot,.) format to (nproma,.,ngpblks) format

IF(LMESSP) THEN
!$OMP PARALLEL DO PRIVATE(JFLD,IROF,JK,IBLOCK,IKBEG,IKEND,ICOUNT,JK1)
  DO JFLD=1,KFIELD
    IROF=0
    DO JK=1,NGPTOT,NPROMA
      IBLOCK=(JK-1)/NPROMA+1
      IKBEG =  JK
      IKEND=MIN(NGPTOT,JK+NPROMA-1)
      ICOUNT=0
      DO JK1=IKBEG,IKEND
        IROF=IROF+1
        ICOUNT=ICOUNT+1
        ZBLOCKS(ICOUNT,JFLD,IBLOCK)=PREEL(IROF,JFLD)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!  Transpose grid column data to longitudinal data for the FFT

IF(LMESSP) THEN
  IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ICOLFLDS*NGPBLKS)
  CALL TRGTOL(ZREEL,ZBLOCKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1,IFFIELDS)
ENDIF
!     Direct Fourier Transforms.

IF(LMESSP) THEN
  CALL FTDIR(ISTROWL,IENDROWL,ZREEL,ZWORK,IWORK,ILATFLDS,IFFIELDS)
ELSE
  DO JGL=1,NDGL
    CALL FFT99(PREEL(1+NSTAGP(JGL),1),ZWORK,&
     &TRIGS(1,JGL),NFAX(1,JGL),1,NBDYSZ,NLOEN(JGL),KFIELD,-1)
  ENDDO
  DO JGL=1,NDGL
    DO JFLD=1,KFIELD
      DO JM=2*(NMEN(JGL)+1)+1,NLOEN(JGL)+2
        PREEL(JM+NSTAGP(JGL),JFLD)=_ZERO_
      ENDDO
    ENDDO
  ENDDO
ENDIF
!     Transfer Fourier data from zreel to zbuf

IF(LMESSP) THEN
  CALL SC2WRF(LLIO,CLCONF,ISTROWL,IENDROWL,NSTAGT1B,ILENB,&
   &ILATFLDS,ZREEL,ZBUF1,IZBUFLEN,IFFIELDS)
ENDIF

!     Transpose Fourier space from partitioning over latitudes to
!     partitioning over wave numbers

IF(LMESSP) THEN
  IF( NPRTRW > 1 )THEN
    CALL TRLTOM(ZBUF,ZBUF1,IZBUFLEN,NSTAGT1B,ILATFLDS*2)
  ELSE
    DO JK=1,NLENGT1B1*2*KFIELD
      ZBUF(JK)=ZBUF1(JK)
    ENDDO
  ENDIF
ENDIF
!     Legendre Transforms.

IF(LIOLPOL) THEN
  IMAXRECS=NSMAX+1
  CALL MIOBUFR(NIOLPOL,NIOBFLP,ZLPBUF,ZLPBUF,NBLIOLP)
  CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
ENDIF

IFC=2*ILATFLDS
IFIRST=1
ILAST=ILATFLDS
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JMLOC,IM,ZLEPO,ZLPBUF,ZAIA,ZSIA,ZIOBUF,ZOA)
DO JMLOC=1,NUMP
  IM = MYMS(JMLOC)
  CALL PRLE2(IM,ZLEPO,ZLPBUF)
  IF (LMESSP) THEN
    CALL PRFI2B(LLIO,ILATFLDS,NSTAGT1B,ILENB,IZBUFLEN,&
     &IM,JMLOC,ZAIA,ZSIA,ZBUF,ZIOBUF)
  ELSE
    CALL PRFI2BO(KFIELD,IM,ZAIA,ZSIA,PREEL)
  ENDIF
  CALL LEDIR(IM,IFC,ZAIA,ZSIA,ZOA,ZLEPO)
  CALL UPDSPB(IM,IFIRST,ILAST,ZOA,PSPEC)
ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE REESPE
