      SUBROUTINE ESPEREEDM(KFLSUR,KFLEV,PSPEC,PREEL)

!**** *ESPEREEDM* -Inverse transform to Grid-point space

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *ESPEREEDM(...)

!        Explicit arguments :
!        --------------------
!           KFLSUR                     : first dimension of PSPEC
!           KFLEV                      : number of levels to be transformed
!                                       (NFLEV for 3D fields and 1 for 2D)
!           PSPEC(KFLSUR,NSEFRE)       : spectral input array
!           PREEL(NGPTOT,KFLEV)        : grid point output array


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!              EZERO   - set a whole array to zero
!              ESPWKB  - interface from spectral array to working array
!              FFT99   - interface to FFT991 (see ECLIB documentation)
!              EASREB0 - interface from working array to gridpoint array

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
!        L. Gerard: 98-12-04  NPRTRW,NPRTRV, MYSETV
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDLSUR   ,NPROMA   ,
     &            NPROMAG  ,NSPEC2   ,NUMP     ,NGPBLKS  ,LADER
      USE YOMLAP   , ONLY : MYMS
      USE YOMGT0B  , ONLY : NLENGT0B1,NSTAGT0B ,NLTSGTB  ,NLTSFTB
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NFFTCR   ,NPRTRW   ,NPRTRV
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMFFT   , ONLY : NFFTW
      USE YEMFFT   , ONLY : TRIGSE   ,NFAXE
      USE YOMIOS   , ONLY : NIOFOU1  ,NUBLITB  ,NUBLITD
      USE YOMMP    , ONLY : MYSETV

      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NGPTOT,KFLEV)
      REAL ZBLOCKS(NPROMA,KFLEV,NGPBLKS)
      REAL ZREEL(NPROMAG*((KFLEV-1)/NPRTRV+1))
      REAL ZFFT(NDGLSUR,2*KFLEV)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZBUF(NLENGT0B1*2*KFLEV)
      REAL ZWORKE(NDGLSUR*NFFTW*NFFTCR)
      INTEGER INUMLF(NPRTRV)
      INTEGER IFLD(2,NPRTRV)
      INTEGER IVAR(NPRTRV)

      INTERFACE
#include "sc2rdf.h"
#include "trmtol.h"
#include "eprfi1b.h"
#include "easreb.h"
      END INTERFACE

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
      ISTROW=1
      IENDROW=NDGLL
      IZBUFLEN=NLENGT0B1*2*KFLEV
!     ------------------------------------------------------------------

!     1.    INVERSE FOURIER TRANSFORM MERIDIONALLY
!     ----------------------------------------------

!*       1.1   SET TO ZERO THE LOCAL ARRAY FOR THE MERIDIONAL FFT


!*       1.2   INTERFACE BETWEEN THE SPECTRAL ARRAYS AND WORKING ARRAYS

      IFTM=2
      DO JMLOC=1,NUMP

        IM = MYMS(JMLOC)

        ZFFT(1:NDGLSUR,1:2*KFLEV)=0.0

        CALL EPRFI1B(IM,ZFFT,PSPEC,1,KFLEV)

!        1.3.  INVERSE MERIDIONAL FFT

        CALL FFT99(ZFFT,ZWORKE,TRIGSE,NFAXE,1,NDGLSUR,NDGLG
     &                     ,KFLEV*IFTM,1)

!        1.4.  INTERFACE BETWEEN THE WORKING ARRAY AND THE GRID POINT ARRAY

        ILENB=2*KFLEV
        LLIO=.FALSE.
        IFLDS=KFLEV
        CALL EASREB(LLIO,IFLDS,NSTAGT0B,ILENB,IZBUFLEN,IM,JMLOC,
     &              ZFFT,ZBUF,ZBUF)

      ENDDO

!     TRANSPOSE FOURIER SPACE FROM PARTITIONING OVER WAVE NUMBERS
!     TO PARTITIONING OVER LATITUDES

      IF( NPRTRW.GT.1 )THEN
        CALL TRMTOL(ZBUF,IZBUFLEN,
     &              NLTSGTB,NLTSFTB,NSTAGT0B,2*ILATFLDS)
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

      IBUFLEN=MAX(NPROMAG*ILATFLDS,
     &             NPROMA*ICOLFLDS*((NGPTOT-1)/NPROMA+1))
      CALL TRLTOG(ZREEL,ZBLOCKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)

!     Transform from (nproma,.,ngpblks) format to (ngptot,.) format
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
            PREEL(IROF,JFLD)=ZBLOCKS(ICOUNT,JFLD,IBLOCK)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ESPEREEDM
