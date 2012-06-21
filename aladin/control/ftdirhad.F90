SUBROUTINE FTDIRHAD(CDCONF,KMLATLAG,KSTROWL,KENDROWL,KFLDSGT1,&
                    &KBLOCKS,PWORK,KWORK,PGT1)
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
!        =99-03-29= Deborah Salmond  JUMP in FFT changed to 1
!        Modified : 99-05-28  D.Salmond - Optimise copies in trltom/trmtol. 
!        Modified : 99-08     D.Salmond - Remove NSLBCT for LMESSP=.TRUE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLSUR   ,NFLEVL   ,NFLEVG   ,&
            &NFTHER   ,NFPASS   ,NPROMA   ,NPROMAG  ,NFGPUA   ,&
            &NG2D1    ,NG3D1    ,NG3D1N   ,NGT1     ,NGPBLKS  ,&
            &NDLUXL   ,NDLON
USE YOMCT0   , ONLY : NFFTCR   ,NMESSP   ,NPRTRV   ,LIOFOU1  ,&
            &LMESSP   ,LOUTPUT  ,LELAM
USE YOMIOS   , ONLY : NBLIODFA ,NBLIODFB
USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NCIST    ,NCIEND
USE YOMGEM   , ONLY : NSTAGP
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMLUN   , ONLY : NULOUT
USE YOMFFT   , ONLY : NFFTW
USE YOMMP    , ONLY : MYSETB   ,NUMLL    ,NPSP     ,NONL     ,&
            &NPTRFLOFF,MYSETV  ,MYSETW   ,NULTPP
USE YOMGC    , ONLY : GM       ,OROG
USE YEMDIM   , ONLY : NGALEF   ,LECOBI
USE YEMCT0   , ONLY : NECRIPL  ,NECOAD
USE YEMBICU  , ONLY : EALFA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBLOCKS
INTEGER_M :: KENDROWL
INTEGER_M :: KFLDSGT1
INTEGER_M :: KMLATLAG
INTEGER_M :: KSTROWL
INTEGER_M :: KWORK



CHARACTER*9 CDCONF
REAL_B :: PWORK(NDLSUR*NFFTW*NFFTCR)
REAL_B :: PGT1(NPROMA,NGT1+NFGPUA,KBLOCKS)

REAL_B :: ZGT1F(NGT1,NPROMAG)
REAL_B :: ZGT1(NDLON,NGT1)
REAL_B :: ZGM(NDLON)
REAL_B :: ZOROG(NDLON)
REAL_B, ALLOCATABLE ::ZALFA(:,:)

INTEGER_M :: ITABLE1(2*NMESSP,NG3D1+NG2D1,NPRTRV)
INTEGER_M :: IVAR1(NPRTRV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFFIELDS
INTEGER_M :: IAT1, IBUFLEN, ICOLFLDS, IDIVT1, IEND, IEND1,&
             &IENDV, IFLDS, IFLDSFLT, IFLDSGT1, IFLDST1, &
             &IFLEN1, IHVT1, IHVT1L, IHVT1M, IIT1, IIT1L, &
             &IIT1M, ILATFLDS, ILENB, ILT1, ILT1L, ILT1M, &
             &INUL, IO3T1, IO3T1L, IO3T1M, IQT1, IQT1L, &
             &IQT1M, ISPD1, ISPD1L, ISPD1M, ISPT1, ISPT1L, &
             &ISPT1M, IST, ISTV, ISVD1, ISVD1L, ISVD1M, &
             &ISVT1, ISVT1L, ISVT1M, ITT1, ITT1L, ITT1M, &
             &IUT1, IUT1L, IVORT1, IVT1, IVT1L, JB, JGL, &
             &JJ  ,JI


INTERFACE
#include "sc2wrfad.h"
END INTERFACE


LOGICAL  ::  LLFIRST=.TRUE.

!     ------------------------------------------------------------------
!*       1.        WRITE OUT FOURIER DATA
!                  ----------------------

IF (LELAM) THEN
  ALLOCATE(ZALFA(NDLON,NGALEF))
ENDIF

IFFIELDS=NGT1
IF(LMESSP)THEN
  KSTROWL=1
  KENDROWL=NULTPP(MYSETW)
ELSE
  KSTROWL=MAX(1,NSLBCT(1,KMLATLAG))
  KENDROWL=MIN(NDGL,NSLBCT(2,KMLATLAG))
ENDIF

IF (LMESSP) THEN
  IFLDS=NGT1+NFGPUA

  IFLEN1=NG3D1+NG2D1
  CALL SUTRDIR(CDCONF(7:7),IVAR1,ITABLE1,IFLEN1)

  IF( LOUTPUT.AND.LLFIRST )THEN
    LLFIRST=.FALSE.
    DO JB=1,NPRTRV
      WRITE(UNIT=NULOUT,FMT='('' FTDIRHAD: ITABLE1 FOR B-SET'',I4)') JB
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(1,JJ,JB),JJ=1,IFLEN1)
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(2,JJ,JB),JJ=1,IFLEN1)
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       1.1    COMPUTE ADRESSES

IF (LELAM.AND.LECOBI.AND.NECRIPL == 1) THEN
  IF ((CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.&
   &CDCONF(6:6) == '1').AND.CDCONF(5:5) == '0')THEN
    IF (NECOAD < 0) THEN
      CALL SC2CGAP(IVORT1,IDIVT1,IUT1,IVT1,IUT1L,IVT1L &
       &,IHVT1,ITT1,IQT1,IO3T1,ILT1,IIT1,ISPD1,ISVD1 &
       &,IHVT1L,ITT1L,IQT1L,IO3T1L,ILT1L,IIT1L,ISPD1L,ISVD1L &
       &,IHVT1M,ITT1M,IQT1M,IO3T1M,ILT1M,IIT1M,ISPD1M,ISVD1M &
       &,ISVT1,ISVT1L,ISVT1M,ISPT1,ISPT1L,ISPT1M,INUL,IAT1,INUL &
       &,INUL,INUL,IFLDSGT1,IFLDSFLT,.FALSE.,.FALSE.,.FALSE.&
       &,NPSP,NFLEVL)
    ENDIF
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       1.2   ZERO T1 ARRAY
CALL GSTATS(33,0)

ZGT1F(1:NG3D1*NFLEVL+NG2D1*NPSP,:)=_ZERO_

!*       1.1   WRITE OUT FOURIER DATA

IF (CDCONF(8:8) == 'A'.OR.CDCONF(8:8) == 'T') THEN
  ILENB=NBLIODFA
ELSE
  ILENB=NBLIODFB
ENDIF
IFLDST1=2*NFLEVL+NPSP+NFTHER*NFLEVL+NFPASS*NFLEVL
CALL SC2WRFAD(LIOFOU1,CDCONF(7:7),KSTROWL,KENDROWL,&
              &NSTAGT0B,ILENB,IFLDST1,ZGT1F,GT0BUF,NLENGT0B,IFFIELDS)

!*       1.3   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESS=.T. CASE)
!*             IT HAS BEEN ALLOCATED IN LTDIRHAD

IF (LMESSP.AND.ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)
IF (LMESSP.AND.ALLOCATED(GTXBUF)) DEALLOCATE(GTXBUF)

!     ------------------------------------------------------------------

!*       2.    DIRECT FOURIER TRANSFORMS.
!              --------------------------

CALL FTDIRAD(KSTROWL,KENDROWL,ZGT1F,PWORK,KWORK,IFLDST1,IFFIELDS)
CALL GSTATS(33,1)

!*       3.    T1-COUPLING
!              -----------

IF (LELAM.AND.LECOBI.AND.NECRIPL == 1) THEN
  IF ((CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.&
   &CDCONF(6:6) == '1').AND.CDCONF(5:5) == '0') THEN
    IF (NECOAD < 0) THEN
      DO JGL=KSTROWL,KENDROWL
        IF (LMESSP) THEN
          ISTV=(JGL-1)*NONL(NPTRFLOFF+JGL,MYSETB)+1
          IENDV=ISTV+NONL(NPTRFLOFF+JGL,MYSETB)-1
          IST =NCIST(JGL)
          IEND1=IST+NDLUXL(NPTRFLOFF+JGL,MYSETB)-1
          IEND=NCIEND(JGL)
        ELSE
          ISTV =NSTAGP(JGL)+1
          IENDV=ISTV+NDLON-1
          IST =NDIST(JGL)
          IEND1=NDIEND(JGL)
          IEND=NCIEND(JGL)
        ENDIF
        ZGT1=_ZERO_
        ZALFA(1:IENDV-ISTV+1,:)=EALFA(ISTV:IENDV,:)
        ZGM(1:IENDV-ISTV+1)=GM(ISTV:IENDV)
        ZOROG(1:IENDV-ISTV+1)=OROG(ISTV:IENDV)
        DO JJ=1,IFFIELDS
          DO JI=IST,IEND1
            ZGT1(JI-IST+1,JJ)=ZGT1F(JJ,JI)
          ENDDO
        ENDDO
        CALL ELSCOT1AD(CDCONF(4:4),JGL,ZGM,ZOROG,ZALFA &
         &,ZGT1(1,IUT1),ZGT1(1,IVT1),ZGT1(1,ITT1)&
         &,ZGT1(1,IQT1),ZGT1(1,ILT1),ZGT1(1,IIT1)&
         &,ZGT1(1,ISPD1),ZGT1(1,ISVD1),ZGT1(1,ISVT1)&
         &,ZGT1(1,ISPT1))
        DO JJ=1,IFFIELDS
          DO JI=IST,IEND
            ZGT1F(JJ,JI)=ZGT1(JI-IST+1,JJ)
          ENDDO
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDIF


!  Transpose grid column data to longitudinal data for the FFT

IF (LMESSP) THEN
  IF ( CDCONF(7:7) == 'A'.OR.CDCONF(7:7) == 'T' )THEN
    ILATFLDS=NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
    ICOLFLDS=NFLEVG*NG3D1N+NG2D1
  ELSE
    CALL ABOR1(' FTDIRHAD : invalid CDCONF(7:7) config')
  ENDIF
  IF( KFLDSGT1 /= ICOLFLDS )THEN
    CALL ABOR1(' FTDIRHAD : KFLDSGT1 /= ICOLFLDS')
  ENDIF
  IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*IFLDS*NGPBLKS)
  CALL GSTATS(83,0)
  CALL TRLTOG(ZGT1F,PGT1,ILATFLDS,IFLDS,IBUFLEN,IVAR1,ITABLE1,IFLEN1,IFFIELDS)
  CALL GSTATS(83,1)

! Be careful : We have transposed, so now we have nflevl levels locally

  KFLDSGT1=ILATFLDS
ELSE

  DO JJ=1,IFLDST1
    DO JI=1,NPROMAG
      PGT1(JI,JJ,1)=ZGT1F(JJ,JI)
    ENDDO
  ENDDO

ENDIF

IF (LELAM) THEN
  DEALLOCATE(ZALFA)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE FTDIRHAD
