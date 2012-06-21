SUBROUTINE SULAP

!**** *SULAP * - Routine to initialize the Laplace space working common

!     Purpose.
!     --------
!           Initialize COMMON YOMLAP , initialize pointer arrays.

!**   Interface.
!     ----------
!        *CALL* *SULAP *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMLAP, corresponding arrays of the area 1 of the memory manager

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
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
!        P. Marquet : 91-02-15 : NACRN,NACN0,NAXRN,NAXN0,
!                                RCAPIN,RCAPDI,RXAPIN,RXAPDI
!        D. Giard   : 93-03-19 : NATN0,RTAPIN,RTAPDI,NLTN added
!                                RXAPIN,RXAPDI suppressed
!                                Legendre transf. with NTMAX
!        L. Isaksen : 93-06-07 : REPSNM now a 1D triangle
!        K. YESSAD (MARCH 1995): Add new index array NSE0.
!        L. Isaksen : 95-06-06 : Reordering of spectral arrays
!        D. Giard   : 95-08-30 : corrections, suppression of NAXRN,
!                                NAXN0, NATN0, NACRN, NACN0, NSCREL
!        L. Isaksen : 96-02-20 : NASM0G,NSPINDXG,NVAINDX added
!        L. Isaksen : 96-05-05 : Change definitions of NVALUE, NxVALUE
!        Modified SEPT 1996 by K. YESSAD:
!          - Spectral transforms for transmission coefficients.
!     ------------------------------------------------------------------

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,LOUTPUT  ,LALLOPR  ,&
            &LELAM    ,NPROC
USE YOMCST   , ONLY : RA
USE YOMDIM   , ONLY : NSMAX    ,NSEFRE   ,NCMAX    ,&
            &NTMAX    ,NUMP     ,NUMCP    ,NUMTP    ,NMSMAX  ,&
            &NSPEC2MX ,NSPEC2G
USE YOMLAP   , ONLY : NLSCM    ,NLACM    ,NLCM     ,NLSCN    ,&
            &NLACN    ,NLCN     ,NASN0    ,NASM0    ,&
            &NASM0G   ,NASRN    ,NATM0    ,NVALUE   ,NCVALUE  ,&
            &NTVALUE  ,NSTREL   ,MYMS     ,NSPINDX  ,NSPINDXG ,&
            &NVAINDX  ,NSPZERO  ,NSE0     ,NSPNSUM  ,&
            &RLAPDI   ,RLAPIN   ,RCAPDI   ,&
            &RCAPIN   ,RTAPDI   ,RTAPIN   ,RLGRIDFAC
USE YOMLAP1  , ONLY : NVAINDXG  ,NSPEC2GP
USE YOMCVA   , ONLY : NVAFRE
USE YOMMP    , ONLY : MYSETW   ,NPROCM    ,NALLMS   ,NUMPP    ,&
            &NPTRMS  ,NPRCIDS
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NSTTYP   ,RSTRET
USE YOMNUD   , ONLY : LNUDG
USE YOMJG    , ONLY : NGEOBAL  ,NGEOCOR

!     ------------------------------------------------------------------

IMPLICIT NONE

! * LOCAL PARAMETER INTEGER SCALARS:
INTEGER_M, PARAMETER :: JPKS=KIND(RLAPDI)
INTEGER_M, PARAMETER :: JPKD=KIND(_ONE_)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: I, IC, ICONF, IM, INSM, ISEFRE,&
             &IU, JIR, JM, JMLOC, JN, JROC, ISETA, ISETB, IA, IB,&
             &JNM, JSP, ISPEC2

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IKNTMP(0:NMSMAX),IKMTMP(0:NSMAX)
INTEGER_M :: ISPINDX(NSEFRE)
INTEGER_M :: IVAINDX(NSPEC2MX)
INTEGER_M :: ISPINDXG(NSPEC2G)

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLP

#include "fcdble.h"
!      -----------------------------------------------------------------

!*       1.    Initialize Laplace space positioning.
!              -------------------------------------

ICONF=NCONF/100

DO JM=0,NSMAX
  NLCM(JM)=NSMAX+1-JM
  NLSCM(JM)=(NLCM(JM)+1)/2
  NLACM(JM)=NLCM(JM)/2
ENDDO

DO JN=0,NSMAX
  NLCN(JN)=JN+1
  NLSCN(JN)=(NLCN(JN)+1)/2
  NLACN(JN)=NLCN(JN)/2
ENDDO

DO JN=0,NSMAX
  NASN0(JN)=JN*JN+JN+1
  NASRN(JN)=JN
ENDDO

DO JM=0,NSMAX
  NSE0(JM)=(NSMAX+1)*(NSMAX+2)/2-(NSMAX+1-JM)*(NSMAX+2-JM)/2
ENDDO

!  NATLM0 is initialized in surinc.F. It will be moved to sump.F later.

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' NLCM,NLSCM,NLACM'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NLCM
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NLSCM
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NLACM
  WRITE(UNIT=NULOUT,FMT='('' NLCN,NLSCN,NLACN'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NLCN
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NLSCN
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NLACN
  WRITE(UNIT=NULOUT,FMT='('' NASN0,NASRN'')')
  WRITE(UNIT=NULOUT,FMT='(16(1X,I6))')NASN0
  WRITE(UNIT=NULOUT,FMT='(16(1X,I6))')NASRN
  WRITE(UNIT=NULOUT,FMT='('' NSE0 '')')
  WRITE(UNIT=NULOUT,FMT='(16(1X,I6))')NSE0
ENDIF

!      -----------------------------------------------------------------

!*       2.    Initialize Laplacian operator and its inverse.
!              ----------------------------------------------

DO JN=1,NSMAX+2
  RLAPDI(JN)=REAL(-REAL(JN*(JN+1),JPKD)/(REAL(RA,JPKD)*REAL(RA,JPKD)),JPKS)
  RLAPIN(JN)=REAL(-(REAL(RA,JPKD)*REAL(RA,JPKD))/REAL(JN*(JN+1),JPKD),JPKS)
ENDDO
RLAPDI(0)=0._JPRB
RLAPIN(0)=0._JPRB
RLAPDI(-1)=_ZERO_
RLAPIN(-1)=_ZERO_
DO JN=1,NCMAX
  RCAPDI(JN)=REAL(-REAL(JN*(JN+1),JPKD)/(REAL(RA,JPKD)*REAL(RA,JPKD)),JPKS)
  RCAPIN(JN)=REAL(-(REAL(RA,JPKD)*REAL(RA,JPKD))/REAL(JN*(JN+1),JPKD),JPKS)
ENDDO
RCAPDI(0)=0._JPRB
RCAPIN(0)=0._JPRB
DO JN=1,NTMAX
  RTAPDI(JN)=REAL(-REAL(JN*(JN+1),JPKD)/(REAL(RA,JPKD)*REAL(RA,JPKD)),JPKS)
  RTAPIN(JN)=REAL(-(REAL(RA,JPKD)*REAL(RA,JPKD))/REAL(JN*(JN+1),JPKD),JPKS)
ENDDO
RTAPDI(0)=0._JPRB
RTAPIN(0)=0._JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLAPDI
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLAPIN
ENDIF

!      -----------------------------------------------------------------

!*       3.    Initialize arrays used in the Legendre transforms.
!              --------------------------------------------------


IF (.NOT.LELAM) THEN
  IC=1
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=IM,NSMAX
      NVALUE(IC  )=JN
      NVALUE(IC+1)=JN
      IC=IC+2
    ENDDO
  ENDDO

  IF (NGEOCOR == 2.OR.NSTTYP /= 1.OR.ABS(RSTRET-_ONE_) >= 1.E-14_JPRB) THEN
    IC=1
    DO JMLOC=1,NUMCP
      IM=MYMS(JMLOC)
      DO JN=IM,NCMAX
        NCVALUE(IC  )=JN
        NCVALUE(IC+1)=JN
        IC=IC+2
      ENDDO
    ENDDO

    IC=1
    DO JMLOC=1,NUMTP
      IM=MYMS(JMLOC)
      DO JN=IM,NTMAX
        NTVALUE(IC  )=JN
        NTVALUE(IC+1)=JN
        IC=IC+2
      ENDDO
    ENDDO
  ENDIF

!      -----------------------------------------------------------------

!*       4.    Spectral control variable and state variable relationship
!              ---------------------------------------------------------

  I=0
  DO JN=0,NSMAX
    DO JM=-JN,JN
      IF (NPROCM(ABS(JM)) == MYSETW) THEN
        I=I+1
        IF (JM < 0) THEN
          ISPINDX(I)=NASM0(ABS(JM))+(JN-ABS(JM))*2+1
        ELSE
          ISPINDX(I)=NASM0(JM)+(JN-JM)*2
        ENDIF
      ENDIF
    ENDDO
    NSPNSUM(JN)=I
  ENDDO

! Global version is needed for control space calculations

  INSM=1
  DO JM=0,NSMAX
    NASM0G(JM)=INSM
    INSM=INSM+(NSMAX+1-JM)*2
  ENDDO

  IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
    WRITE(UNIT=NULOUT,FMT='('' NASM0G '')')
    WRITE(UNIT=NULOUT,FMT='(14(1X,I6))')NASM0G
  ENDIF

  IF (ICONF /= 0.AND.ICONF /= 2) THEN
    I=0
    DO JN=0,NSMAX
      DO JM=-JN,JN
        I=I+1
        IF (JM < 0) THEN
          NSPINDXG(I)=NASM0G(ABS(JM))+(JN-ABS(JM))*2+1
        ELSE
          NSPINDXG(I)=NASM0G(JM)+(JN-JM)*2
        ENDIF
      ENDDO
    ENDDO
  ENDIF

! Relationship between control variable space and global spectral space
! Also used for spectral nudging data extraction

  IF ((ICONF /= 0.AND.ICONF /= 2).OR.LNUDG) THEN

! Set up NVAINDX

    I=0
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=IM,NSMAX
        NVAINDX(I+1)=NASM0G(IM)+(JN-IM)*2
        NVAINDX(I+2)=NASM0G(IM)+(JN-IM)*2+1
        I=I+2
      ENDDO
    ENDDO

! Set up NVAINDXG and NSPEC2GP

    DO JROC=1,NPROC
      CALL PE2SET(NPRCIDS(JROC),IA,IB,ISETA,ISETB)

      ISPEC2=0
      DO JMLOC=1,NUMPP(ISETA)
        IM=NALLMS(NPTRMS(ISETA)-1+JMLOC)
        DO JN=IM,NSMAX
          IVAINDX(ISPEC2+1)=NASM0G(IM)+(JN-IM)*2
          IVAINDX(ISPEC2+2)=NASM0G(IM)+(JN-IM)*2+1
          ISPEC2=ISPEC2+2
        ENDDO
      ENDDO
      NSPEC2GP(JROC)=ISPEC2

      ISPINDXG(:)=0
      DO JNM=1,NVAFRE
        ISPINDXG(NSPINDXG(JNM))=JNM
      ENDDO

      DO JSP=1,NSPEC2GP(JROC)
        IF( ISPINDXG(IVAINDX(JSP)) /= 0 )THEN
          NVAINDXG(JSP,JROC)=ISPINDXG(IVAINDX(JSP))
        ELSE
          NVAINDXG(JSP,JROC)=0
        ENDIF
      ENDDO
    ENDDO

  ENDIF

!  Define imaginary m=0 positions.

  DO JN=0,NSMAX
    NSPZERO(JN)=1+JN*2+1
  ENDDO

ELSE  ! lam case
  CALL ELLIPS(NSMAX,NMSMAX,IKNTMP,IKMTMP)
  I=0
  DO JN=0,NSMAX
    DO JM=0,IKMTMP(JN)
      IF (NPROCM(JM) == MYSETW) I=I+4
    ENDDO
    NSPNSUM(JN)=I
  ENDDO
ENDIF

!  Correspondance between NSMAX- and NTMAX- spectral arrays

IF (NGEOBAL == 2.OR.NGEOCOR == 2.OR.NSMAX < NTMAX) THEN
  I=0
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=IM,NSMAX
      DO JIR=0,1
        I=I+1
        NSTREL(I)=NATM0(IM)+(JN-IM)*2+JIR
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,'('' NSPNSUM : SPECTRAL COEFFICIENTS UP TO''&
   &,'' TOTAL WAVE NUMBER N (INCL.)'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,I6))')NSPNSUM
ENDIF

! Now we know the proper dimension of NSPINDX : ALLOCATE and FILL

ISEFRE=NSPNSUM(NSMAX)
ALLOCATE(NSPINDX(ISEFRE))
LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
IF(LLP)WRITE(IU,9) 'NSPINDX  ',SIZE(NSPINDX  ),SHAPE(NSPINDX  )
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (.NOT.LELAM) NSPINDX(1:ISEFRE)=ISPINDX(1:ISEFRE)

! Filter for spectral geopotential fields in the linear grid case

DO JN=0,NSMAX
  RLGRIDFAC(JN)=_ONE_/(_ONE_+10._JPRB*(REAL(JN,JPRB)/NSMAX)**6)
ENDDO
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' Linear grid spectral filter'')')
  WRITE(UNIT=NULOUT,FMT='(10(1X,F9.7))') RLGRIDFAC
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SULAP
