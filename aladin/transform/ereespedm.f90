      SUBROUTINE EREESPEDM(KFLSUR,KFLEV,PSPEC,PREEL)

!**** *EREESPEDM* -Direct transform to spectral harmonics

!     Purpose.
!     --------
!     Direct transform from grid-point to spectral space.

!**   Interface.
!     ----------
!        *CALL* *EREESPEDM(KFLSUR,KFLEV,PSPEC,PREEL)

!        Explicit arguments :
!        --------------------
!           KFLSUR                     : first dimension of PSPEC
!           KFLEV                      : number of levels to be transformed
!                                        (NFLEV for 3D fields, 1 for 2D fields)
!           PSPEC(KFLSUR,NSEFRE)       : spectral array (output)
!           PREEL(NGPTOT,KFLEV)        : grid point array (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                FFT99   - from ECLIB (see ECLIB documentation)
!                EZERO   - set a whole array to zero
!                EPRFIB0 - interface from gridpoint array to working array
!                EWKSPB  - interface from working array to spectral array

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-06
!        C. FISCHER : 98-01-07 add array ZBLOCKS
!        L. Gerard: 98-12-04 NPRTRW  ,NPRTRV, MYSETV

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDLSUR   ,NPROMA   ,
     &            NPROMAG  ,NSPEC2   ,NUMP     ,NGPBLKS
      USE YOMLAP   , ONLY : MYMS
      USE YOMGT0B  , ONLY : NLENGT1B1,NSTAGT1B ,NLTSGTB  ,NLTSFTB
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NFFTCR   ,NPRGPEW  ,NPRTRW   ,NPRTRV
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMFFT   , ONLY : NFFTW
      USE YOMMP    , ONLY : MYSETV

      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NGPTOT,KFLEV)
      REAL ZBLOCKS(NPROMA,KFLEV,NGPBLKS)
      REAL ZREEL(NPROMAG*((KFLEV-1)/MIN(NPRGPEW,NPRTRV)+1))
      REAL ZFFT(NDGLSUR,2*KFLEV)
      REAL ZBUF(NLENGT1B1*2*KFLEV)
      REAL ZIOBUF(1,NDGLG)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZWORKE(NDGLSUR*NFFTW*NFFTCR)
      INTEGER INUMLF(NPRTRV)
      INTEGER IFLD(2,NPRTRV)
      INTEGER IVAR(NPRTRV)
      CHARACTER*1 CLCONF

      INTERFACE
#include "sc2wrf.h"
#include "trltom.h"
#include "eupdspb.h"
#include "eprfib.h"
      END INTERFACE


!  Initialisation

      IF( KFLEV.EQ.1 )THEN
        DO JROCB=1,NPRTRV-1
          INUMLF(JROCB)=0
        ENDDO
        INUMLF(NPRTRV)=1
      ELSE
        IFLDPP=KFLEV/NPRTRV
        IREST=KFLEV-IFLDPP*NPRTRV
        DO JROCB=1,NPRTRV
          IF( JROCB.LE.IREST )THEN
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
      ICOLFLDS=KFLEV
      IWORK=NDLSUR*NFFTW*NFFTCR
      ISTROWL=1
      IENDROWL=NDGLL
      IZBUFLEN=NLENGT1B1*2*KFLEV
      IWORKE=NDGLSUR*NFFTW*NFFTCR

!  Transpose grid column data to longitudinal data for the FFT

      IBUFLEN=MAX(NPROMAG*ILATFLDS,
     &             NPROMA*ICOLFLDS*((NGPTOT-1)/NPROMA+1))

!     Transform from (ngptot,.) format to (nproma,.,ngpblks) format

      DO JFLD=1,KFLEV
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
      CALL TRGTOL(ZREEL,ZBLOCKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)

!     ------------------------------------------------------------------

!*       1.    DIRECT FOURIER TRANSFORM ZONALLY
!              ---------------------------------

      CALL FTDIR(ISTROWL,IENDROWL,ZREEL,ZWORK,IWORK,ILATFLDS)

!     ------------------------------------------------------------------

!     Transfer Fourier data from zreel to zbuf

      LLIO=.FALSE.
      ILENB=1
      CLCONF='A'
      CALL SC2WRF(LLIO,CLCONF,ISTROWL,IENDROWL,NSTAGT1B,ILENB,
     &            ILATFLDS,ZREEL,ZBUF,IZBUFLEN)


!     Transpose Fourier space from partitioning over latitudes to
!     partitioning over wave numbers

      IF( NPRTRW.GT.1 )THEN
        CALL TRLTOM(ZBUF,IZBUFLEN,NLTSGTB,NLTSFTB,NSTAGT1B,ILATFLDS*2)
      ENDIF

!*       3.    DIRECT FOURIER TRANSFORM MERIDIONALLY
!              --------------------------------------

!*       3.1   SET TO ZERO THE LOCAL ARRAYS FOR THE MERIDIONAL FFT

      ILEN=NDGLSUR*KFLEV*2


!*       3.2   INTERFACE BETWEEN GRID POINT ARRAY AND WORKING ARRAY


!     IMD=2*IM1,BECAUSE IN EPRFIB0 THE GRID-POINT ARRAY STARTS AT ZERO

      DO JMLOC=1,NUMP
        IM = MYMS(JMLOC)

        ZFFT(1:NDGLSUR,1:2*KFLEV)=0.0

        LDIO=.FALSE.
        CALL EPRFIB(LDIO,ILATFLDS,NSTAGT1B,ILENB,IM,JMLOC,
     &              ZFFT,ZBUF,ZIOBUF)


!*       3.3   THE TRANSFORM

        IFC=2*ILATFLDS
        CALL EFDIR(IM,IFC,ZFFT,ZWORKE,IWORKE)


!*      3.4.  INTERFACE BETWEEN THE WORKING ARRAYS AND THE SPECTRAL ARRAYS


        IFIRST=1
        ILAST=ILATFLDS
        CALL EUPDSPB(IM,IFIRST,ILAST,ZFFT,PSPEC)

      ENDDO

      RETURN
      END SUBROUTINE EREESPEDM
