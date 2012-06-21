      SUBROUTINE REESPEDM(KFLSUR,KFIELD,PSPEC,PREEL)

!**** *REESPEDM* -Direct transform to Spherical harmonics

!     Purpose.
!     --------
!     Direct transform from grid-point to spectral space.

!**   Interface.
!     ----------
!        *CALL* *REESPEDM(KFLSUR,KFIELD,PSPEC,PREEL)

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
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGLL    ,NDLSUR   ,NPROMA   ,
     &            NPROMAG  ,NSPEC2   ,NLED1    ,NLED3    ,NLED4    ,
     &            NUMP     ,NGPBLKS
      USE YOMCT0   , ONLY : NFFTCR   ,NPROCA   ,NPROCB
      USE YOMFFT   , ONLY : NFFTW
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMGT0B  , ONLY : NLENGT1B1,NSTAGT1B ,NLTSGTB  ,NLTSFTB
      USE YOMLAP   , ONLY : MYMS
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMMP    , ONLY : MYSETB

      IMPLICIT LOGICAL (L)
      REAL PSPEC(KFLSUR,NSPEC2)
      REAL PREEL(NGPTOT,KFIELD)
      REAL ZBLOCKS(NPROMA,KFIELD,NGPBLKS)
      REAL ZREEL(NPROMAG*((KFIELD-1)/NPROCB+1))
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZBUF(NLENGT1B1*2*KFIELD)
      REAL ZLEPO(NLED3,0:NLED1)
      REAL ZSIA(0:NLED1,2*KFIELD)
      REAL ZAIA(0:NLED1,2*KFIELD)
      REAL ZOA(NLED4,2*KFIELD)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)
      REAL ZIOBUF(1,NDGL)
      INTEGER IFLD(2,NPROCB)
      INTEGER IVAR(NPROCB)
      INTEGER INUMLF(NPROCB)
      CHARACTER*1 CLCONF

      INTERFACE
#include "sc2wrf.h"
#include "trltom.h"
#include "prfi2b.h"
#include "updspb.h"
      END INTERFACE


!  Initialisation

      IF( KFIELD.EQ.1 )THEN
        DO JROCB=1,NPROCB-1
          INUMLF(JROCB)=0
        ENDDO
        INUMLF(NPROCB)=1
      ELSE
        IFLDPP=KFIELD/NPROCB
        IREST=KFIELD-IFLDPP*NPROCB
        DO JROCB=1,NPROCB
          IF( JROCB.LE.IREST )THEN
            INUMLF(JROCB)=IFLDPP+1
          ELSE
            INUMLF(JROCB)=IFLDPP
          ENDIF
        ENDDO
      ENDIF
      IPTR=1
      DO JROCB=1,NPROCB
        IFLD(1,JROCB)=IPTR
        IFLD(2,JROCB)=IPTR+INUMLF(JROCB)-1
        IPTR=IPTR+INUMLF(JROCB)
        IVAR(JROCB)=1
      ENDDO
      ILATFLDS=INUMLF(MYSETB)
      ICOLFLDS=KFIELD
      IWORK=NDLSUR*NFFTW*NFFTCR
      ISTROWL=1
      IENDROWL=NDGLL
      IZBUFLEN=NLENGT1B1*2*KFIELD

!     Transform from (ngptot,.) format to (nproma,.,ngpblks) format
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
!  Transpose grid column data to longitudinal data for the FFT

      IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ICOLFLDS*NGPBLKS)
      CALL TRGTOL(ZREEL,ZBLOCKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)

!     Direct Fourier Transforms.

      CALL FTDIR(ISTROWL,IENDROWL,ZREEL,ZWORK,IWORK,ILATFLDS)


!     Transfer Fourier data from zreel to zbuf

      LLIO=.FALSE.
      ILENB=1
      CLCONF='A'
      CALL SC2WRF(LLIO,CLCONF,ISTROWL,IENDROWL,NSTAGT1B,ILENB,
     &            ILATFLDS,ZREEL,ZBUF,IZBUFLEN)


!     Transpose Fourier space from partitioning over latitudes to
!     partitioning over wave numbers

      IF( NPROCA.GT.1 )THEN
        CALL TRLTOM(ZBUF,IZBUFLEN,IZBUFLEN,
     &              NLTSGTB,NLTSFTB,NSTAGT1B,ILATFLDS*2)
      ENDIF

!     Legendre Transforms.

      DO JMLOC=1,NUMP
        IM = MYMS(JMLOC)
        CALL PRLE2(IM,ZLEPO,ZLPBUF)
        LLIO=.FALSE.
        CALL PRFI2B(LLIO,ILATFLDS,NSTAGT1B,ILENB,IZBUFLEN,
     &              IM,JMLOC,ZAIA,ZSIA,ZBUF,ZIOBUF)
        IFC=2*ILATFLDS
        CALL LEDIR(IM,IFC,ZAIA,ZSIA,ZOA,ZLEPO)
        IFIRST=1
        ILAST=ILATFLDS
        CALL UPDSPB(IM,IFIRST,ILAST,ZOA,PSPEC)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE REESPEDM
