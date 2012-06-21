SUBROUTINE FTINVHAD(CDCONF,LDERR,LDOROGTV,KSTROW,KENDROW,&
                    &KBLOCKS,PWORK,KWORK,PGT0)
!****-------------------------------------------------------------------
!**** *FTINVHAD* - Control routine for inverse Fourier Transform -Adjoint
!****-------------------------------------------------------------------
!     Purpose. - Control routine for inverse Fourier Transform - Adjoint

!**   Interface.
!     ----------
!        *CALL* *FTINVHAD (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        ------------------    LDERR -
!                              LDOROGTV -
!                              KSTROW -
!                              KENDROW -
!                              KBLOCK  -
!                              PWORK   -
!                              KWORK   -
!                              PGT0   -

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!         L. Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-02-20
!        Modified : 98-06-08 P. LeMoigne  - Phasing with CY19 of Arpege/Ifs
!        Modified 97-12-18 E. Holm: Call to SC2CGAP changed (incl. ozone)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDLSUR   ,NFLEVL   ,NPROMA   ,NPROMAG  ,&
            &NFGPUA   ,NG2D0    ,NG3D0    ,NGT0     ,NGPBLKS
USE YOMCT0   , ONLY : NFFTCR   ,NMESSP   ,NPRINTLEV,NPRTRV   ,&
            &LIOFOU1  ,LMESSP   ,LOUTPUT  ,LALLOPR  ,LELAM    ,&
            &LRUBC
USE YOMIOS   , ONLY : NIOFOU1  ,NBLIOIFB ,NBLIOIFD
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMLUN   , ONLY : NULOUT
USE YOMFFT   , ONLY : NFFTW
USE YOMMP    , ONLY : NPSP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBLOCKS
INTEGER_M :: KENDROW
INTEGER_M :: KSTROW
INTEGER_M :: KWORK

!     DUMMY LOGICAL SCALARS
LOGICAL LDERR
LOGICAL LDOROGTV



CHARACTER*1 CDCONF
REAL_B :: PWORK(NDLSUR*NFFTW*NFFTCR)
REAL_B :: PGT0(NPROMA,NGT0+NFGPUA,KBLOCKS)

REAL_B :: ZGT0F(NPROMAG,NGT0+NFGPUA)

INTEGER_M :: ITABLE0(2*NMESSP,NG3D0+NG2D0,NPRTRV)
INTEGER_M :: IVAR0(NPRTRV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IDIVT0, IFLDS, IFLDSFLT, IFLDSGT0,&
             &IFLEN0, IHVT0, IHVT0L, IHVT0M, IIT0, IIT0L, &
             &IIT0M, ILATFLDS, ILENB, ILT0, ILT0L, ILT0M, &
             &INUL, IO3T0, IO3T0L, IO3T0M, IORT0, IORT0L, &
             &IORT0M, IQT0, IQT0L, IQT0M, ISPD0, ISPD0L, &
             &ISPD0M, ISPT0, ISPT0L, ISPT0M, ISVD0, ISVD0L, &
             &ISVD0M, ISVT0, ISVT0L, ISVT0M, ITT0, ITT0L, &
             &ITT0M, IUT0, IUT0L, IVORT0, IVT0, IVT0L, &
             &JB, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLP

!     LOCAL REAL SCALARS
REAL_B :: ZGP0


INTERFACE
#include "sc2rdfad.h"
END INTERFACE



!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------

IF(LMESSP) THEN
  IFLDS=NGT0+NFGPUA

  IFLEN0=NG3D0+NG2D0
  CALL SUTRINV(CDCONF,IVAR0,ITABLE0,IFLEN0,LDERR,.FALSE.)

  IF( LOUTPUT.AND.LLFIRST )THEN
    LLFIRST=.FALSE.
    DO JB=1,NPRTRV
      WRITE(UNIT=NULOUT,FMT='('' FTINVHAD: ITABLE0 FOR B-SET'',I4)') JB
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE0(1,JJ,JB),JJ=1,IFLEN0)
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE0(2,JJ,JB),JJ=1,IFLEN0)
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------


!*       3.   FOURIER SPACE COMPUTATIONS : INVERSE FOURIER TRANSFORM
!             ------------------------------------------------------

CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
 &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
 &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
 &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
 &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,INUL,INUL,IORT0,IORT0L &
 &,IORT0M,IFLDSGT0,IFLDSFLT,LDERR,LDOROGTV,LRUBC,NPSP,NFLEVL)

IF (LMESSP) THEN
!       Transpose the longitudinal FFT data structures to grid columns (adjoint)
!       The adjoint of TRLTOG is TRGTOL

  ILATFLDS=IFLDSGT0
  IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*IFLDS*NGPBLKS)
  ZGT0F(:,:)=_ZERO_
  CALL GSTATS(82,0)
  CALL TRGTOL(ZGT0F,PGT0,ILATFLDS,IFLDS,IBUFLEN,IVAR0,ITABLE0,IFLEN0)
  CALL GSTATS(82,1)
ELSE

!       For the shared memory version only a plain copy is required

  ZGT0F(:,1:IFLDSGT0)=PGT0(:,1:IFLDSGT0,1)
ENDIF

CALL GSTATS(32,0)
CALL FTINVAD(KSTROW,KENDROW,ZGT0F,PWORK,KWORK,IFLDSGT0)

IF(LDOROGTV)THEN
  CALL SC2FSCAD(KSTROW,KENDROW,LDERR,LDOROGTV &
   &,ZGT0F(1,IUT0)  ,ZGT0F(1,IVT0)  ,ZGT0F(1,IHVT0)&
   &,ZGT0F(1,ISVT0) ,ZGT0F(1,ISPT0) ,ZGT0F(1,IORT0),ZGT0F(1,IHVT0M)&
   &,ZGT0F(1,ISVT0M),ZGT0F(1,ISPT0M),ZGT0F(1,IORT0M),ZGT0F(1,IUT0L)&
   &,ZGT0F(1,IVT0L) ,ZGT0F(1,IHVT0L),ZGT0F(1,ISVT0L)&
   &,ZGT0F(1,ISPT0L),ZGT0F(1,IORT0L))
ELSE
  IF (LELAM) THEN
    CALL ESC2XDAD(KSTROW,KENDROW,LDERR &
     &,ZGT0F(1,IUT0)  ,ZGT0F(1,IVT0)  ,ZGT0F(1,IHVT0)&
     &,ZGT0F(1,ISVT0) ,ZGT0F(1,ISPT0) ,ZGT0F(1,IUT0L)&
     &,ZGT0F(1,IVT0L) ,ZGT0F(1,IHVT0L),ZGT0F(1,ISVT0L)&
     &,ZGT0F(1,ISPT0L))
  ELSE
    CALL SC2FSCAD(KSTROW,KENDROW,LDERR,LDOROGTV &
     &,ZGT0F(1,IUT0)  ,ZGT0F(1,IVT0)  ,ZGT0F(1,IHVT0)&
     &,ZGT0F(1,ISVT0) ,ZGT0F(1,ISPT0) ,ZGP0,ZGT0F(1,IHVT0M)&
     &,ZGT0F(1,ISVT0M),ZGT0F(1,ISPT0M),ZGP0,ZGT0F(1,IUT0L)&
     &,ZGT0F(1,IVT0L) ,ZGT0F(1,IHVT0L),ZGT0F(1,ISVT0L)&
     &,ZGT0F(1,ISPT0L),ZGP0          )
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2.    READ IN FOURIER DATA.
!           ---------------------

IF (LMESSP) THEN
  LLP=NPRINTLEV >= 1.OR.LALLOPR
  ALLOCATE(GT0BUF(NLENGT0B))
  IF(LLP)WRITE(NULOUT,9) 'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
ENDIF
IF(CDCONF == 'A') THEN
  ILENB=NBLIOIFD
ELSE
  ILENB=NBLIOIFB
ENDIF
CALL SC2RDFAD(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B,&
   &ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGT0F,LDERR)

CALL GSTATS(32,1)
!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE FTINVHAD
