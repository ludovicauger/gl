      SUBROUTINE UVSPEDM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KOUTP)

!**** *UVSPEDM - Compute spectral vorticity and divergence from physical
!                space u and v for DM.

!     Purpose.
!     --------
!     Compute vorticity and divergence or psi and khi from u and v.

!**   Interface.
!     ----------
!        *CALL* *UVSPEDM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KOUTP)

!        Explicit arguments :
!        --------------------
!           PETPSI             : vorticity/stream function (output)
!           PDIKHI             : divergence/vel.potential  (output)
!           PU                 : u velocity (input)
!           PV                 : v velocity (input)
!           KFLSUR             : first dimension of spectral arrays (input)
!           KFIELD             : Number of fields (input)
!           KOUTP              : KOUTP=1 output vor/div (input)
!                              : KOUTP=2 output phi/kai

!        Implicit arguments :
!        --------------------
!           See #include below.

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.
!     ----------
!       Calls FTDIR,SC2WRF,PRLE2,PREPSNM,PRFI2B,LEDIR,UVTVD,UPDSPB.
!       Calls transposition routines TRGTOL and TRLTOM.
!       Is called by UVSPESM.

!     Reference.
!     ----------
!        Documentation ARPEGE about spectral transforms.

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-06-11 Based on UVSPESM

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGLL    ,NDGNH    ,NDLSUR   ,NPROMA   ,
     &            NPROMAG  ,NSPEC2   ,NTMAX    ,NLED1    ,NLED3    ,
     &            NLED4    ,NUMP     ,NGPBLKS
      USE YOMCT0   , ONLY : NFFTCR   ,NPROCA   ,NPROCB
      USE YOMFFT   , ONLY : NFFTW
      USE YOMGEM   , ONLY : NDGLU    ,NGPTOT
      USE YOMGT0B  , ONLY : NLENGT1B1,NSTAGT1B ,NLTSGTB  ,NLTSFTB
      USE YOMLAP   , ONLY : NVALUE   ,MYMS     ,RLAPIN
      USE YOMLEG   , ONLY : RACTHE
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMMP    , ONLY : MYSETB

      IMPLICIT LOGICAL (L)

!     DUMMY:
      REAL,INTENT(OUT)   :: PETPSI(KFLSUR,NSPEC2),PDIKHI(KFLSUR,NSPEC2)
      REAL,INTENT(IN)    :: PU(NGPTOT,KFIELD),PV(NGPTOT,KFIELD)
      INTEGER,INTENT(IN) :: KFLSUR,KFIELD,KOUTP

!     LOCAL:
      REAL ZUBLKS(NPROMA,KFIELD,NGPBLKS)
      REAL ZVBLKS(NPROMA,KFIELD,NGPBLKS)
      REAL ZUREEL(NPROMAG*((KFIELD-1)/NPROCB+1))
      REAL ZVREEL(NPROMAG*((KFIELD-1)/NPROCB+1))
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZUBUF(NLENGT1B1*2*KFIELD)
      REAL ZVBUF(NLENGT1B1*2*KFIELD)
      REAL ZLEPO(NLED3,0:NLED1)
      REAL ZSIA(0:NLED1,4*KFIELD)
      REAL ZAIA(0:NLED1,4*KFIELD)
      REAL ZOA1(NLED4,4*KFIELD), ZOA2(NLED4,4*KFIELD)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)
      REAL ZIOBUF(1,NDGLL)
      REAL ZEPSNM(0:NTMAX+2)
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

!     ------------------------------------------------------------------

!*    INITIALISATION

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
            ZUBLKS(ICOUNT,JFLD,IBLOCK)=PU(IROF,JFLD)
            ZVBLKS(ICOUNT,JFLD,IBLOCK)=PV(IROF,JFLD)
          ENDDO
        ENDDO
      ENDDO

!*    TRANSPOSE GRID COLUMNS DATA TO LONGITUDINAL DATA FOR THE FFT

      IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ICOLFLDS*NGPBLKS)
      CALL TRGTOL(ZUREEL,ZUBLKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)
      CALL TRGTOL(ZVREEL,ZVBLKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)

!*    DIRECT FOURIER TRANSFORMS.

      CALL FTDIR(ISTROWL,IENDROWL,ZUREEL,ZWORK,IWORK,ILATFLDS)
      CALL FTDIR(ISTROWL,IENDROWL,ZVREEL,ZWORK,IWORK,ILATFLDS)

!*    TRANSFER FOURIER DATA FROM ZREEL TO ZBUF

      LLIO=.FALSE.
      ILENB=1
      CLCONF='A'
      CALL SC2WRF(LLIO,CLCONF,ISTROWL,IENDROWL,NSTAGT1B,ILENB,
     &            ILATFLDS,ZUREEL,ZUBUF,IZBUFLEN)
      CALL SC2WRF(LLIO,CLCONF,ISTROWL,IENDROWL,NSTAGT1B,ILENB,
     &            ILATFLDS,ZVREEL,ZVBUF,IZBUFLEN)

!*    TRANSPOSE FOURIER SPACE FROM PARTITIONING OVER LATITUDES
!     TO PARTITIONING OVER WAVE NUMBERS

      IF( NPROCA.GT.1 )THEN
        CALL TRLTOM(ZUBUF,IZBUFLEN,IZBUFLEN,
     &              NLTSGTB,NLTSFTB,NSTAGT1B,ILATFLDS*2)
        CALL TRLTOM(ZVBUF,IZBUFLEN,IZBUFLEN,
     &              NLTSGTB,NLTSFTB,NSTAGT1B,ILATFLDS*2)
      ENDIF

!*    LEGENDRE TRANSFORMS

      DO JMLOC=1,NUMP

        IM = MYMS(JMLOC)

!       * Prepare Legendre polynomials and EPSNM
        CALL PRLE2(IM,ZLEPO,ZLPBUF)
        CALL PREPSNM(IM,JMLOC,ZEPSNM)

!       * Prepare the fields
        LLIO=.FALSE.
        CALL PRFI2B(LLIO,ILATFLDS,NSTAGT1B,ILENB,IZBUFLEN,
     &              IM,JMLOC,ZAIA,ZSIA,ZUBUF,ZIOBUF)
        IV=2*ILATFLDS+1
        CALL PRFI2B(LLIO,ILATFLDS,NSTAGT1B,ILENB,IZBUFLEN,
     &              IM,JMLOC,ZAIA(0,IV),ZSIA(0,IV),ZVBUF,ZIOBUF)

!       * Divide U and V by A*COS(THETA)
        ISL=NDGNH-NDGLU(IM)+1
        ISL=MAX(1,ISL)
        DO J=1,4*ILATFLDS
          DO JGL=ISL,NDGNH
            ZAIA(JGL,J)=ZAIA(JGL,J)*RACTHE(JGL)
            ZSIA(JGL,J)=ZSIA(JGL,J)*RACTHE(JGL)
          ENDDO
        ENDDO

!       * Legendre transform
        IFC=4*ILATFLDS
        CALL LEDIR(IM,IFC,ZAIA,ZSIA,ZOA1,ZLEPO)

!       * Compute vorticity and divergence
        IU=1
        IV=2*ILATFLDS+1
        IVOR=1
        IDIV=2*ILATFLDS+1
        CALL UVTVD(IM,ILATFLDS,ZEPSNM,ZOA1(1,IU),ZOA1(1,IV),
     &             ZOA2(1,IVOR),ZOA2(1,IDIV))

!       * Update spectral array.
        IFIRST=1
        ILAST=ILATFLDS
        CALL UPDSPB(IM,IFIRST,ILAST,ZOA2(1,IVOR),PETPSI)
        CALL UPDSPB(IM,IFIRST,ILAST,ZOA2(1,IDIV),PDIKHI)

      ENDDO

!*    UPDATE FIELDS AND RESOLVE EQ OF POISSON

      IF (KOUTP.EQ.2) THEN
        DO JLEV=1,ILATFLDS
          DO JSP=1,NSPEC2
            PETPSI(JLEV,JSP) = PETPSI(JLEV,JSP)*RLAPIN(NVALUE(JSP))
            PDIKHI(JLEV,JSP) = PDIKHI(JLEV,JSP)*RLAPIN(NVALUE(JSP))
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UVSPEDM
