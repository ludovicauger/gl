      SUBROUTINE SPEREEDM(KFLSUR,KFIELD,PSPEC,PREEL,LDPOLE)

!**** *SPEREEDM* -Inverse transform to Grid-point space

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *SPEREEDM(...)

!        Explicit arguments :
!        --------------------
!           KFLSUR   : first dimension of PSPEC
!           KFIELD   : number of fields to be transformed
!           PSPEC    : spectral input array
!           PREEL    : grid point output array
!           LDPOLE   : true if pole point requested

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGLL    ,NDLSUR   ,NPROMA   ,
     &            NPROMAG  ,NSPEC2   ,NLEI1    ,NLEI3    ,NLEI4    ,
     &            NUMP     ,NGPBLKS  ,LADER
      USE YOMCT0   , ONLY : NFFTCR   ,NPROCA   ,NPROCB
      USE YOMFFT   , ONLY : NFFTW
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMGT0B  , ONLY : NLENGT0B1,NSTAGT0B ,NLTSGTB  ,NLTSFTB
      USE YOMLAP   , ONLY : MYMS
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP  ,NIOFOU1  ,NUBLITB  ,
     &            NUBLITD
      USE YOMMP    , ONLY : MYSETB

      IMPLICIT LOGICAL (L)
      REAL PSPEC(KFLSUR,NSPEC2)
      REAL PREEL(NGPTOT,KFIELD)
      REAL ZBLOCKS(NPROMA,KFIELD,NGPBLKS)
      REAL ZREEL(NPROMAG*((KFIELD-1)/NPROCB+1))
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZBUF(NLENGT0B1*2*KFIELD)
      REAL ZLEPO(0:NLEI3,NLEI4)
      REAL ZSOA(0:NLEI3,2*KFIELD)
      REAL ZAOA(0:NLEI3,2*KFIELD)
      REAL ZIA(NLEI1,2*KFIELD)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)
      REAL ZIOBUF(1,NDGL)
      INTEGER IFLD(2,NPROCB)
      INTEGER IVAR(NPROCB)
      INTEGER INUMLF(NPROCB)

      INTERFACE
#include "sc2rdf.h"
#include "trmtol.h"
#include "prfi1b.h"
#include "asre1b.h"
      END INTERFACE

!  INITIALISATION

      IF( LDPOLE )THEN
        CALL ABOR1(' SPEREEDM : LDPOLE=.TRUE. NOT SUPPORTED')
      ENDIF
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
      ISTROW=1
      IENDROW=NDGLL
      IZBUFLEN=NLENGT0B1*2*KFIELD


!     LEGENDRE TRANSFORMS.

      IFIRST=1
      ILAST=ILATFLDS
      DO JMLOC=1,NUMP
        IM = MYMS(JMLOC)
        CALL PRLE1(IM,ZLEPO,ZLPBUF)
        CALL PRFI1B(IM,ZIA,PSPEC,IFIRST,ILAST)
        IFC=2*ILATFLDS
        CALL LEINV(IM,IFC,ZIA,ZAOA,ZSOA,ZLEPO)
        LLIO=.FALSE.
        ILENB=1
        CALL ASRE1B(LLIO,ILATFLDS,NSTAGT0B,ILENB,
     &              IZBUFLEN,IM,JMLOC,ZAOA,ZSOA,ZBUF,ZIOBUF)
      ENDDO


!     TRANSPOSE FOURIER SPACE FROM PARTITIONING OVER WAVE NUMBERS
!     TO PARTITIONING OVER LATITUDES

      IF( NPROCA.GT.1 )THEN
        CALL TRMTOL(ZBUF,IZBUFLEN,
     &              NLTSGTB,NLTSFTB,NSTAGT0B,ILATFLDS*2)
      ENDIF

!     TRANSFER FOURIER DATA FROM ZBUF TO ZREEL

      LLIO=.FALSE.
      ILENB=1
      LLDERR=.FALSE.
      IF(LADER.AND.LLDERR) THEN
        ISTRIDE=NUBLITD
      ELSE
        ISTRIDE=NUBLITB
      ENDIF
      CALL SC2RDF(LLIO,ISTROW,IENDROW,ILATFLDS,NSTAGT0B,
     &            ILENB,NIOFOU1,ZBUF,IZBUFLEN,ZREEL,ISTRIDE)


!     INVERSE FOURIER TRANSFORMS.

      CALL FTINV(ISTROW,IENDROW,ZREEL,ZWORK,IWORK,ILATFLDS)


!     TRANSPOSE THE LONGITUDINAL FFT DATA STRUCTURES TO GRID COLUMNS

      IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ICOLFLDS*NGPBLKS)
      CALL TRLTOG(ZREEL,ZBLOCKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)

!     Transform from (nproma,.,ngpblks) format to (ngptot,.) format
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
            PREEL(IROF,JFLD)=ZBLOCKS(ICOUNT,JFLD,IBLOCK)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE SPEREEDM
