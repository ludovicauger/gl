      SUBROUTINE FTDIRHAD(CDCONF,KMLATLAG,KSTROWL,KENDROWL,KFLDSGT1,
     &                    KBLOCKS,PWORK,KWORK,PGT1) 
!****-------------------------------------------------------------------
!**** *FTDIRHAD* - Control routine for direct Fourier Transform -Adjoint
!****-------------------------------------------------------------------
!     Purpose. - Control routine for direct Fourier Transform - Adjoint

!**   Interface.
!     ----------
!        *CALL* *FTDIRHAD (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        ------------------    KMLATLAG  -
!                              KSTROWL -
!                              KENDROWL -
!                              KFLDSGT1  -
!                              KBLOCK  -
!                              PWORK   -
!                              KWORK   -
!                              PGT1   -

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!         L. Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-02-20
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLSUR   ,NFLEVL   ,NFLEVG   ,
     &            NFTHER   ,NFPASS   ,NPROMA   ,NPROMAG  ,NFGPUA   ,
     &            NG2D1    ,NG3D1    ,NG3D1N   ,NGT1     ,NGPBLKS
      USE YOMCT0   , ONLY : NFFTCR   ,NMESSP   ,NPRTRV   ,LIOFOU1  ,
     &            LMESSP   ,LOUTPUT
      USE YOMIOS   , ONLY : NBLIODFA ,NBLIODFB
      USE YOMSC2   , ONLY : NSLBCT
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
      USE YOMLUN   , ONLY : NULOUT
      USE YOMFFT   , ONLY : NFFTW
      USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP

      IMPLICIT LOGICAL (L)

      CHARACTER*9 CDCONF
      REAL PWORK(NDLSUR*NFFTW*NFFTCR)
      REAL PGT1(NPROMA,NGT1+NFGPUA,KBLOCKS)

      REAL ZGT1F(NPROMAG,NGT1)

      INTEGER ITABLE1(2*NMESSP,NG3D1+NG2D1,NPRTRV)
      INTEGER IVAR1(NPRTRV)

      INTERFACE
#include "sc2wrfad.h"
      END INTERFACE


      LOGICAL  ::  LLFIRST=.TRUE.

!     ------------------------------------------------------------------
!*       1.        WRITE OUT FOURIER DATA
!                  ----------------------

      KSTROWL=MAX(1,NSLBCT(1,KMLATLAG))
      KENDROWL=MIN(NDGL,NSLBCT(2,KMLATLAG))

      IF (LMESSP) THEN
        IFLDS=NGT1+NFGPUA

        IFLEN1=NG3D1+NG2D1
        CALL SUTRDIR(CDCONF(7:7),IVAR1,ITABLE1,IFLEN1)

        IF( LOUTPUT.AND.LLFIRST )THEN
          LLFIRST=.FALSE.
          DO JB=1,NPRTRV
            WRITE(UNIT=NULOUT,FMT='('' FTDIRHAD: ITABLE1 FOR B-SET'',I4)
     &         ') JB
            WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(1,JJ,JB),
     &         JJ=1,IFLEN1)
            WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(2,JJ,JB),
     &         JJ=1,IFLEN1)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       1.2   ZERO T1 ARRAY
      CALL GSTATS(33,0)

      ZGT1F(:,1:NG3D1*NFLEVL+NG2D1*NPSP)=0.

!*       1.1   WRITE OUT FOURIER DATA

      IF (CDCONF(8:8).EQ.'A'.OR.CDCONF(8:8).EQ.'T') THEN
        ILENB=NBLIODFA
      ELSE
        ILENB=NBLIODFB
      ENDIF
      IFLDST1=2*NFLEVL+NPSP+NFTHER*NFLEVL+NFPASS*NFLEVL
      CALL SC2WRFAD(LIOFOU1,CDCONF(7:7),KSTROWL,KENDROWL,
     &              NSTAGT0B,ILENB,IFLDST1,ZGT1F,GT0BUF,NLENGT0B)

!*       1.3   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESS=.T. CASE)
!*             IT HAS BEEN ALLOCATED IN LTDIRHAD

      IF (LMESSP.AND.ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)

!     ------------------------------------------------------------------

!*       2.    DIRECT FOURIER TRANSFORMS.
!              --------------------------

      CALL FTDIRAD(KSTROWL,KENDROWL,ZGT1F,PWORK,KWORK,IFLDST1)
      CALL GSTATS(33,1)

!  Transpose grid column data to longitudinal data for the FFT

      IF (LMESSP) THEN
        IF ( CDCONF(7:7).EQ.'A'.OR.CDCONF(7:7).EQ.'T' )THEN
          ILATFLDS=NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
          ICOLFLDS=NFLEVG*NG3D1N+NG2D1
        ELSE
          CALL ABOR1(' FTDIRHAD : invalid CDCONF(7:7) config')
        ENDIF
        IF( KFLDSGT1.NE.ICOLFLDS )THEN
          CALL ABOR1(' FTDIRHAD : KFLDSGT1.NE.ICOLFLDS')
        ENDIF
        IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*IFLDS*NGPBLKS)
        CALL GSTATS(83,0)
        CALL TRLTOG(ZGT1F,PGT1,ILATFLDS,IFLDS,IBUFLEN,
     &              IVAR1,ITABLE1,IFLEN1)
        CALL GSTATS(83,1)

! Be careful : We have transposed, so now we have nflevl levels locally

        KFLDSGT1=ILATFLDS
      ELSE
        PGT1(:,1:IFLDST1,1)=ZGT1F(:,1:IFLDST1)
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE FTDIRHAD
